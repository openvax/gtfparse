"""Tests for fixed-column and O(1) quoted-attribute pushdown in _GtfReader (#149)."""

import gzip
import importlib
from io import BytesIO, StringIO

import pandas as pd
import pytest

from gtfparse import (
    GENCODE_BIOTYPE_ALIASES,
    ParsingError,
    parse_gtf,
    parse_gtf_and_expand_attributes,
    read_gtf,
)
from gtfparse._read_csv import _GtfReader, read_fixed_columns
from gtfparse.filters import (
    build_row_filter,
    expand_seqname_variants,
    strip_ensembl_version,
    strip_ensembl_version_bytes,
)

from .data import data_path, optional_polars

ENSEMBL_GTF = data_path("ensembl_grch37.head.gtf")
ENSEMBL_GTF_GZ = data_path("ensembl_grch37.head.gtf.gz")
GENCODE_GTF = data_path("gencode.head.gtf")
GENCODE_REAL_GTF = data_path("gencode.real.head.gtf")


def _assert_same_rows(actual: pd.DataFrame, expected: pd.DataFrame) -> None:
    """Compare filtered DataFrames on values and non-category dtypes."""
    assert list(actual.columns) == list(expected.columns)
    assert len(actual) == len(expected)
    for col in actual.columns:
        pd.testing.assert_series_equal(actual[col], expected[col], check_categorical=False)


def test_strip_ensembl_version_preserves_par_y_and_non_ensembl_ids():
    cases = [
        ("ENSG00000141510.18", "ENSG00000141510"),
        ("ENSG00000141510", "ENSG00000141510"),
        ("ENST00000269305.9", "ENST00000269305"),
        ("ENSMUSG00000059552.14", "ENSMUSG00000059552"),
        ("ENSG00000182378.14_PAR_Y", "ENSG00000182378_PAR_Y"),
        ("ENSG00000182378_PAR_Y", "ENSG00000182378_PAR_Y"),
        ("AT1G01010.1", "AT1G01010.1"),
        ("MSTRG.1", "MSTRG.1"),
        ("ENS.1", "ENS.1"),
        ("ENSG00000141510.", "ENSG00000141510."),
        ("ENSG00000141510.1.2", "ENSG00000141510.1.2"),
    ]
    for raw, expected in cases:
        assert strip_ensembl_version(raw) == expected
        assert strip_ensembl_version_bytes(raw.encode("utf-8")) == expected.encode("utf-8")


def test_expand_seqname_variants_handles_chr_and_mitochondrial_aliases():
    assert {"17", "chr17", "Chr17"}.issubset(expand_seqname_variants("17"))
    assert {"17", "chr17", "Chr17"}.issubset(expand_seqname_variants("chr17"))
    assert {"MT", "M", "chrM", "chrMT"}.issubset(expand_seqname_variants("chrM"))
    assert {"MT", "M", "chrM", "chrMT"}.issubset(expand_seqname_variants("MT"))
    assert expand_seqname_variants("chr") == {"chr"}


@pytest.mark.parametrize("path", [ENSEMBL_GTF, ENSEMBL_GTF_GZ])
def test_ensembl_fixture_parity_for_features_seqnames_genes_and_transcripts(path):
    full = read_gtf(path)
    target_genes = {"SAMD11", "NOC2L"}
    target_gene_ids = set(full.loc[full["gene_name"].isin(target_genes), "gene_id"])
    target_tx_ids = set(
        full.loc[(full["gene_name"] == "SAMD11") & (full["transcript_id"] != ""), "transcript_id"]
    )
    assert len(target_gene_ids) == 2
    assert target_tx_ids

    by_gene_name = read_gtf(path, gene_names=target_genes)
    expected_gene = full.loc[full["gene_name"].isin(target_genes)].reset_index(drop=True)
    _assert_same_rows(
        by_gene_name[expected_gene.columns.intersection(by_gene_name.columns)],
        expected_gene[expected_gene.columns.intersection(by_gene_name.columns)],
    )
    assert len(by_gene_name) == len(expected_gene)
    assert set(by_gene_name["gene_name"]) == target_genes

    # Versioned Ensembl queries must match bare Ensembl GTF IDs by default.
    versioned_gene_ids = {f"{gid}.99" for gid in target_gene_ids}
    by_gene_id = read_gtf(path, gene_ids=versioned_gene_ids, features={"exon", "CDS"})
    expected_gid = full.loc[
        full["gene_id"].isin(target_gene_ids) & full["feature"].isin({"exon", "CDS"})
    ].reset_index(drop=True)
    assert len(by_gene_id) == len(expected_gid)
    assert by_gene_id["start"].tolist() == expected_gid["start"].tolist()
    assert by_gene_id["feature"].tolist() == expected_gid["feature"].tolist()

    # Transcript filter + seqname normalization ("chr1" matching Ensembl "1").
    by_tx = read_gtf(
        path,
        seqnames="chr1",
        normalize_seqnames=True,
        transcript_ids=iter(target_tx_ids),
        usecols=["seqname", "feature", "start", "end", "transcript_id"],
    )
    expected_tx = full.loc[
        full["transcript_id"].isin(target_tx_ids),
        ["seqname", "feature", "start", "end", "transcript_id"],
    ].reset_index(drop=True)
    _assert_same_rows(by_tx, expected_tx)

    # Exact seqname "chr1" without normalization does not match Ensembl "1".
    exact_chr1 = read_gtf(path, seqnames="chr1", normalize_seqnames=False)
    assert len(exact_chr1) == 0


def test_gencode_fixture_bare_ids_tags_and_aliases():
    full = read_gtf(GENCODE_REAL_GTF, attribute_aliases=GENCODE_BIOTYPE_ALIASES)
    first_gene_versioned = full["gene_id"].iloc[0]
    assert "." in first_gene_versioned
    first_gene_bare = strip_ensembl_version(first_gene_versioned)

    # Bare gene_id matches versioned GENCODE gene_id by default.
    bare_match = read_gtf(
        GENCODE_REAL_GTF,
        gene_ids=first_gene_bare,
        seqnames="1",
        normalize_seqnames=True,
        attribute_aliases=GENCODE_BIOTYPE_ALIASES,
    )
    expected = full.loc[full["gene_id"] == first_gene_versioned].reset_index(drop=True)
    assert len(bare_match) == len(expected)
    assert bare_match["gene_id"].tolist() == expected["gene_id"].tolist()
    assert "gene_biotype" in bare_match.columns

    # Strict mode rejects bare query against versioned GENCODE ID.
    strict_miss = read_gtf(
        GENCODE_REAL_GTF,
        gene_ids=first_gene_bare,
        strip_ensembl_versions=False,
    )
    assert len(strict_miss) == 0

    # Strict mode accepts exact versioned ID.
    strict_hit = read_gtf(
        GENCODE_REAL_GTF,
        gene_ids=first_gene_versioned,
        strip_ensembl_versions=False,
    )
    assert len(strict_hit) == len(expected)

    # General attribute_filters matches repeated tag attributes.
    if "tag" in full.columns:
        sample_tags = [t for cell in full["tag"] if cell for t in cell.split(",")]
        if sample_tags:
            chosen_tag = sample_tags[0]
            tagged = read_gtf(GENCODE_REAL_GTF, attribute_filters={"tag": chosen_tag})
            expected_tagged = full.loc[
                full["tag"].apply(lambda cell: chosen_tag in cell.split(",") if cell else False)
            ]
            assert len(tagged) == len(expected_tagged)


def test_par_y_loci_and_non_ensembl_dotted_ids_do_not_collide():
    gtf = (
        'chrX\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG00000182378.14"; gene_name "PLCXD1";\n'
        'chrY\tHAVANA\tgene\t1\t100\t.\t+\t.\tgene_id "ENSG00000182378.14_PAR_Y"; gene_name "PLCXD1";\n'
        'chr1\tTAIR\ttranscript\t1\t50\t.\t+\t.\tgene_id "AT1G01010"; transcript_id "AT1G01010.1";\n'
        'chr1\tTAIR\ttranscript\t1\t60\t.\t+\t.\tgene_id "AT1G01010"; transcript_id "AT1G01010.2";\n'
    )
    x_only = read_gtf(StringIO(gtf), gene_ids="ENSG00000182378")
    assert x_only["seqname"].tolist() == ["chrX"]

    y_only = read_gtf(StringIO(gtf), gene_ids="ENSG00000182378_PAR_Y")
    assert y_only["seqname"].tolist() == ["chrY"]

    y_from_versioned = read_gtf(StringIO(gtf), gene_ids="ENSG00000182378.99_PAR_Y")
    assert y_from_versioned["seqname"].tolist() == ["chrY"]

    tair_isoform_1 = read_gtf(StringIO(gtf), transcript_ids="AT1G01010.1")
    assert tair_isoform_1["transcript_id"].tolist() == ["AT1G01010.1"]


def test_nonstandard_syntax_decoy_quotes_repeated_tags_utf8_and_crlf():
    gtf = (
        '\ufeff#comment with gene_name "TP53"\r\n'
        'chr17\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "G1"; gene_name  "TP53";\r\n'
        "chr17\tsrc\texon\t11\t20\t.\t+\t.\tgene_id \"G2\"; gene_name 'TP53';\r\n"
        'chr17\tsrc\texon\t21\t30\t.\t+\t.\tgene_id "G3"; gene_name TP53;\r\n'
        'chr17\tsrc\texon\t31\t40\t.\t+\t.\tgene_id "G4"; note \'decoy; gene_name "TP53"\'; gene_name "OTHER";\r\n'
        'chr17\tsrc\texon\t41\t50\t.\t+\t.\tgene_id "G5"; other_gene_name "TP53"; gene_name "OTHER";\r\n'
        'chr17\tsrc\texon\t51\t60\t.\t+\t.\tgene_id "G6"; gene_name "gene_name";\r\n'
        'chr17\tsrc\texon\t61\t70\t.\t+\t.\tgene_id "G7"; note "café"; gene_name "TP53";\r\n'
        'chr17\tsrc\texon\t71\t80\t.\t+\t.\tgene_id "G8"; tag "basic"; tag "MANE_Select"; gene_name "OTHER";\r\n'
        'chr17\tsrc\texon\t81\t90\t.\t+\t.\tgene_id "G9"; gene_name "OTHER"; gene_name  "TP53";\r\n'
        'chr17\tsrc\texon\t85\t90\t.\t+\t.\tgene_id "G9B"; note "foo gene_name "; gene_name "TP53";\r\n'
        'chrM\tsrc\tCDS\t91\t99\t.\t+\t0\tgene_id "G10"; note "5\' UTR"; gene_name "MT-CO1";\r\n'
    )
    tp53 = read_gtf(StringIO(gtf), gene_names="TP53")
    assert tp53["gene_id"].tolist() == ["G1", "G2", "G3", "G7", "G9", "G9B"]
    # Also verify decoy `note "foo gene_name "` directly through _GtfReader on the main thread.
    decoy_line = b'chr17\tsrc\texon\t85\t90\t.\t+\t.\tgene_id "G9B"; note "foo gene_name "; gene_name "TP53";\n'
    with _GtfReader(BytesIO(decoy_line), row_filter=build_row_filter(gene_names="TP53")) as r:
        assert r.read() == decoy_line

    mane = read_gtf(StringIO(gtf), attribute_filters={"tag": "MANE_Select"})
    assert mane["gene_id"].tolist() == ["G8"]

    joined_tags = read_gtf(StringIO(gtf), attribute_filters={"tag": "basic,MANE_Select"})
    assert joined_tags["gene_id"].tolist() == ["G8"]

    cafe = read_gtf(StringIO(gtf), attribute_filters={"note": "café"})
    assert cafe["gene_id"].tolist() == ["G7"]

    mito = read_gtf(StringIO(gtf), seqnames="MT", normalize_seqnames=True, gene_names="MT-CO1")
    assert mito["gene_id"].tolist() == ["G10"]


def test_pushdown_skips_discarded_rows_before_arrow_and_attribute_expansion(monkeypatch):
    read_gtf_mod = importlib.import_module("gtfparse.read_gtf")

    gtf = "".join(
        f"chr{(i % 5) + 1}\tsrc\t{'exon' if i % 2 == 0 else 'CDS'}\t{i + 1}\t{i + 10}\t.\t+\t.\t"
        f'gene_id "ENSG{i:011d}.1"; gene_name "GENE_{i % 20}";\n'
        for i in range(200)
    )
    # 1. Verify _GtfReader itself filters rows before PyArrow ever reads them.
    row_filter = build_row_filter(seqnames="chr1", features="exon", gene_names="GENE_0")
    with _GtfReader(BytesIO(gtf.encode("utf-8")), row_filter=row_filter) as reader:
        emitted = reader.read()
        assert reader.rows_seen == 200
        assert reader.rows_kept == 10
        assert emitted.count(b"\n") == 10

    # 2. Verify expand_attribute_strings only receives the 10 matching rows, not 200.
    seen_batch_lengths = []
    orig_expand = read_gtf_mod.expand_attribute_strings

    def recording_expand(values, *args, **kwargs):
        seen_batch_lengths.append(len(values))
        return orig_expand(values, *args, **kwargs)

    monkeypatch.setattr(read_gtf_mod, "expand_attribute_strings", recording_expand)
    df = read_gtf(StringIO(gtf), seqnames="chr1", features="exon", gene_names="GENE_0")
    assert len(df) == 10
    assert seen_batch_lengths == [10]


@pytest.mark.parametrize(
    "result_type", [pytest.param("polars", marks=optional_polars), "pandas", "dict"]
)
@pytest.mark.parametrize("expand", [True, False])
def test_zero_match_filters_return_empty_schema_while_empty_gtf_still_raises(result_type, expand):
    gtf = '1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "G1"; gene_name "TP53";\n'
    events = []
    result = read_gtf(
        StringIO(gtf),
        gene_names="NONEXISTENT",
        expand_attribute_column=expand,
        result_type=result_type,
        progress_callback=lambda *event: events.append(event),
    )
    if result_type == "dict":
        assert all(len(col) == 0 for col in result.values())
        assert "seqname" in result
    else:
        assert len(result) == 0
        assert "seqname" in result.columns
        assert "start" in result.columns
        if expand:
            assert "attribute" not in result.columns
        else:
            assert "attribute" in result.columns
    expected_events = [("read", 0, None), ("read", 0, 0)]
    if expand:
        expected_events.append(("attributes", 0, 0))
    expected_events += [("convert", 0, None), ("convert", 0, 0)]
    assert events == expected_events

    # Empty collections also yield 0 rows cleanly on valid non-empty input.
    for empty_kwargs in (
        {"features": []},
        {"seqnames": set()},
        {"gene_names": iter(())},
        {"attribute_filters": {"tag": []}},
    ):
        empty_df = read_gtf(StringIO(gtf), **empty_kwargs)
        assert len(empty_df) == 0

    # Empty / comment-only input still raises ParsingError even with filters active.
    with pytest.raises(ParsingError):
        read_gtf(StringIO("#header only\n"), gene_names="TP53")


def test_malformed_lines_still_raise_even_when_filtered_out():
    gtf = '1\ttest\tgene\t1\t100\t.\t+\t.\tgene_id "G1";\nbad_line_without_tabs\n'
    with pytest.raises(ParsingError, match="nine GTF fields"):
        read_gtf(StringIO(gtf), features="CDS")
    with pytest.raises(ParsingError, match="nine GTF fields"):
        read_gtf(StringIO(gtf), gene_names="MISSING")


def test_combined_gene_ids_and_attribute_filters_intersect():
    gtf = (
        '1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id "ENSG00000000001.1";\n'
        '1\tsrc\tgene\t11\t20\t.\t+\t.\tgene_id "ENSG00000000002.1";\n'
        '1\tsrc\tgene\t21\t30\t.\t+\t.\tgene_id "ENSG00000000003.1";\n'
    )
    df = read_gtf(
        StringIO(gtf),
        gene_ids=["ENSG00000000001", "ENSG00000000002"],
        attribute_filters={"gene_id": ["ENSG00000000002.9", "ENSG00000000003"]},
    )
    assert df["gene_id"].tolist() == ["ENSG00000000002.1"]


def test_completeness_parse_gtf_and_fix_quotes_with_row_filters():
    gtf = (
        '1\tsrc\ttranscript\t1\t12\t.\t+\t.\tgene_id "G1"; gene_name "A"; transcript_id "T1";\n'
        '1\tsrc\texon\t1\t12\t.\t+\t.\tgene_id "G1"; gene_name "A"; transcript_id "T1";\n'
        '1\tsrc\tCDS\t1\t9\t.\t+\t0\tgene_id "G1"; gene_name "A"; transcript_id "T1";\n'
        '1\tsrc\tstart_codon\t1\t3\t.\t+\t0\tgene_id "G1"; gene_name "A"; transcript_id "T1";\n'
        '1\tsrc\tstop_codon\t10\t12\t.\t+\t0\tgene_id "G1"; gene_name "A"; transcript_id "T1";\n'
        '2\tsrc\texon\t1\t12\t.\t+\t.\tgene_id "G2"; gene_name "B"; transcript_id "T2";\n'
        '2\tsrc\tCDS\t1\t9\t.\t+\t0\tgene_id "G2"; gene_name "B"; transcript_id "T2";\n'
    )
    exons_a = read_gtf(
        StringIO(gtf),
        gene_names="A",
        features="exon",
        flag_incomplete_transcripts=True,
    )
    assert exons_a["transcript_id"].tolist() == ["T1"]
    assert exons_a["transcript_complete"].tolist() == [True]

    exons_b = read_gtf(
        StringIO(gtf),
        gene_names="B",
        features="exon",
        flag_incomplete_transcripts=True,
    )
    assert exons_b["transcript_id"].tolist() == ["T2"]
    assert exons_b["transcript_complete"].tolist() == [False]

    # parse_gtf and parse_gtf_and_expand_attributes support all new pushdown filters.
    raw = parse_gtf(StringIO(gtf), seqnames="2", features="CDS", gene_names="B")
    assert len(raw) == 1
    assert raw["seqname"].tolist() == ["2"]

    expanded = parse_gtf_and_expand_attributes(
        StringIO(gtf),
        restrict_attribute_columns=["transcript_id"],
        gene_names="B",
        features="exon",
    )
    assert expanded["transcript_id"].tolist() == ["T2"]
    assert "gene_name" not in expanded.columns

    # Opt-in fix_quotes_columns still precedes filtering on mutated columns.
    quoted = 'chr;-1\tsrc\tgene;-x\t1\t10\t.\t+\t.\tgene_id "G1"; gene_name "A";\n'
    cleaned = parse_gtf(
        StringIO(quoted),
        seqnames="chr-1",
        features="gene-x",
        gene_names="A",
        fix_quotes_columns=["seqname", "feature"],
    )
    assert cleaned["seqname"].tolist() == ["chr-1"]
    assert cleaned["feature"].tolist() == ["gene-x"]

    quoted_attr = (
        '1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id "G1"; gene_name ;"TP53";\n'
        '1\tsrc\tgene\t11\t20\t.\t+\t.\tgene_id "G2"; gene_name "OTHER";\n'
    )
    cleaned_attr = parse_gtf(
        StringIO(quoted_attr),
        gene_names="TP53",
        fix_quotes_columns=["attribute"],
    )
    assert cleaned_attr["start"].tolist() == [1]

    # Multi-attribute filters and unusual quote shapes stay exact on both fast and fallback paths.
    tricky = (
        '1\tsrc\texon\t1\t10\t.\t+\t.\tgene_id "G1"; gene_name "TP53"; biotype "protein_coding";\n'
        '1\tsrc\texon\t11\t20\t.\t+\t.\tgene_id "G2"; gene_name "TP53"; biotype "lncRNA";\n'
        '1\tsrc\texon\t21\t30\t.\t+\t.\tnote "unterminated; gene_name "TP53"; biotype "protein_coding";\n'
        '1\tsrc\texon\t31\t40\t.\t+\t.\tgene_id "G4"; gene_name "TP53"trailing; biotype "protein_coding";\n'
        '1\tsrc\texon\t41\t50\t.\t+\t.\tgene_id "G5"; gene_name "unterminated;\n'
        '1\tsrc\texon\t51\t60\t.\t+\t.\tgene_id "G6"; tag "a"; tag "b"; biotype "protein_coding";\n'
        '1\tsrc\texon\t61\t70\t.\t+\t.\tgene_id "G7"; other_gene_name "X"; gene_name "OTHER"; biotype "protein_coding";\n'
        '1\tsrc\texon\t71\t80\t.\t+\t.\tgene_id "G8"; gene_name "A"; gene_name "B"; biotype "protein_coding";\n'
    )
    multi = read_gtf(
        StringIO(tricky),
        seqnames="1",
        features="exon",
        gene_names="TP53",
        attribute_filters={"biotype": "protein_coding"},
    )
    assert multi["start"].tolist() == [1, 31]

    # Repeated non-matching standard attributes, multi-attribute misses, and comma-target misses.
    assert len(read_gtf(StringIO(tricky), attribute_filters={"tag": "missing"})) == 0
    assert len(read_gtf(StringIO(tricky), attribute_filters={"tag": "a,missing"})) == 0
    assert len(read_gtf(StringIO(tricky), attribute_filters={"gene_name": "TP53"})) == 3
    assert len(read_gtf(StringIO(tricky), attribute_filters={"gene_name": "C"})) == 0
    assert (
        len(
            read_gtf(
                StringIO(tricky),
                gene_names="A",
                attribute_filters={"biotype": "lncRNA"},
            )
        )
        == 0
    )

    # Verify GtfRowFilter.matches_line across seqname, feature, CRLF, and attribute misses.
    row_filter = build_row_filter(
        seqnames="1",
        features="exon",
        gene_names="TP53",
        attribute_filters={"biotype": "protein_coding"},
    )
    assert row_filter is not None
    lines = [line.encode("utf-8") for line in tricky.splitlines()]
    assert [row_filter.matches_line(line) for line in lines[:5]] == [
        True,
        False,
        False,
        True,
        False,
    ]
    assert row_filter.matches_line(lines[0] + b"\r") is True
    assert row_filter.matches_line(b"2" + lines[0][1:]) is False
    assert row_filter.matches_line(lines[0].replace(b"\texon\t", b"\tCDS\t")) is False
    feat_only = build_row_filter(features="exon")
    assert feat_only is not None
    assert feat_only.matches_line(lines[0]) is True
    assert feat_only.matches_line(lines[0].replace(b"\texon\t", b"\tCDS\t")) is False

    # Exercise _GtfReader multi-attribute, feature-only, CRLF, and fallback paths on the main thread.
    tricky_with_comments = (
        "#header\r\n"
        + tricky.replace("\n", "\r\n")
        + '1\tsrc\texon\t81\t90\t.\t+\t.\tgene_id "G9"; gene_name  "TP53";\r\n'
        + '1\tsrc\texon\t91\t100\t.\t+\t.\tgene_id "G10"; gene_name "A"; gene_name "B"; gene_name  "Z";\r\n'
    )
    for flt, expected_rows in (
        (build_row_filter(features="exon"), 10),
        (build_row_filter(seqnames="2"), 0),
        (build_row_filter(gene_names="TP53", attribute_filters={"biotype": "protein_coding"}), 2),
        (build_row_filter(gene_names="TP53", attribute_filters={"biotype": "missing"}), 0),
        (build_row_filter(attribute_filters={"tag": "a,b"}), 1),
        (build_row_filter(attribute_filters={"tag": "a,missing"}), 0),
        (build_row_filter(attribute_filters={"tag": []}), 0),
        (build_row_filter(attribute_filters={"gene_name": "C"}), 0),
        (build_row_filter(attribute_filters={"gene_name": "Z"}), 1),
        (build_row_filter(attribute_filters={"missing_key": "X"}), 0),
        (build_row_filter(gene_ids="G4"), 1),
    ):
        with _GtfReader(BytesIO(tricky_with_comments.encode("utf-8")), row_filter=flt) as r:
            assert r.read().count(b"\n") == expected_rows
            assert r.rows_kept == expected_rows

    # Deferred attribute filter after fix_quotes_columns handles missing (".") attributes.
    dot_attr = (
        "1\tsrc\tgene\t1\t10\t.\t+\t.\t.\n"
        '1\tsrc\tgene\t11\t20\t.\t+\t.\tgene_id "G1"; gene_name ;"TP53";\n'
    )
    cleaned_dot = parse_gtf(
        StringIO(dot_attr),
        gene_names="TP53",
        fix_quotes_columns=["attribute"],
    )
    assert cleaned_dot["start"].tolist() == [11]

    # Gzipped BytesIO stream works through read_fixed_columns directly (both row_filter and features).
    gz_stream = BytesIO(gzip.compress(gtf.encode("utf-8")))
    fixed = read_fixed_columns(gz_stream, row_filter=build_row_filter(seqnames="2", features="CDS"))
    assert len(fixed) == 1
    fixed_features = read_fixed_columns(StringIO(gtf), features="CDS")
    assert len(fixed_features) == 2
    with pytest.raises(ValueError, match="not both"):
        read_fixed_columns(StringIO(gtf), features="CDS", row_filter=row_filter)


@pytest.mark.parametrize(
    "kwargs,exc_type",
    [
        ({"attribute_filters": [("gene_name", "A")]}, TypeError),
        ({"attribute_filters": {"seqname": "1"}}, ValueError),
        ({"attribute_filters": {"feature": "exon"}}, ValueError),
        ({"attribute_filters": {"": "A"}}, ValueError),
        ({"attribute_filters": {"bad key": "A"}}, ValueError),
        ({"attribute_filters": {123: "A"}}, TypeError),
        ({"seqnames": b"chr1"}, TypeError),
        ({"gene_names": [123]}, TypeError),
    ],
)
def test_invalid_filter_arguments_fail_before_reading(kwargs, exc_type):
    source = StringIO('1\tsrc\tgene\t1\t10\t.\t+\t.\tgene_id "G1";\n')
    events = []
    with pytest.raises(exc_type):
        read_gtf(source, progress_callback=lambda *event: events.append(event), **kwargs)
    assert source.tell() == 0
    assert events == []
