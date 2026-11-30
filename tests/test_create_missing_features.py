from io import StringIO

import pandas as pd

from gtfparse import create_missing_features, parse_gtf_and_expand_attributes

# two lines from the Ensembl 54 human GTF containing only a stop_codon and
# exon features, but from which gene and transcript information could be
# inferred
GTF_TEXT = "\n".join(
    [
        "# seqname biotype feature start end score strand frame attribute",
        "".join(
            [
                """18\tprotein_coding\tstop_codon\t32630766\t32630768\t.\t-\t0\t""",
                """gene_id "ENSG00000134779"; transcript_id "ENST00000334295"; exon_number "7";"""
                """ gene_name "C18orf10";""",
                """ transcript_name "C18orf10-201";""",
            ]
        ),
        "".join(
            [
                """18\tprotein_coding\texon\t32663078\t32663157\t.\t+\t.\tgene_id "ENSG00000150477"; """,
                """transcript_id "ENST00000383055"; exon_number "1"; gene_name "KIAA1328"; """,
                """transcript_name "KIAA1328-202";""",
            ]
        ),
    ]
)


GTF_DATAFRAME = parse_gtf_and_expand_attributes(StringIO(GTF_TEXT))


def test_create_missing_features_identity():
    df_should_be_same = create_missing_features(GTF_DATAFRAME, {})
    assert len(GTF_DATAFRAME) == len(df_should_be_same), "GTF DataFrames should be same size"


def _check_expanded_dataframe(df):
    assert "gene" in set(df["feature"]), "Extended GTF should contain gene feature"
    assert "transcript" in set(df["feature"]), "Extended GTF should contain transcript feature"

    C18orf10_201_transcript_mask = (df["feature"] == "transcript") & (
        df["transcript_name"] == "C18orf10-201"
    )
    assert len(df[C18orf10_201_transcript_mask]) == 1, (
        "Expected only 1 gene entry for C18orf10-201, got %s" % (df[C18orf10_201_transcript_mask],)
    )
    transcript_seqname = df[C18orf10_201_transcript_mask].seqname.iloc[0]
    assert transcript_seqname == "18", "Wrong seqname for C18orf10-201: %s" % transcript_seqname
    transcript_start = df[C18orf10_201_transcript_mask].start.iloc[0]
    assert transcript_start == 32630766, "Wrong start for C18orf10-201: %s" % transcript_start
    transcript_end = df[C18orf10_201_transcript_mask].end.iloc[0]
    assert transcript_end == 32630768, "Wrong end for C18orf10-201: %s" % transcript_end
    transcript_strand = df[C18orf10_201_transcript_mask].strand.iloc[0]
    assert transcript_strand == "-", "Wrong strand for C18orf10-201: %s" % transcript_strand

    KIAA1328_gene_mask = (df["feature"] == "gene") & (df["gene_name"] == "KIAA1328")
    assert len(df[KIAA1328_gene_mask]) == 1, "Expected only 1 gene entry for KIAA1328"
    gene_seqname = df[KIAA1328_gene_mask].seqname.iloc[0]
    assert gene_seqname == "18", "Wrong seqname for KIAA1328: %s" % gene_seqname
    gene_start = df[KIAA1328_gene_mask].start.iloc[0]
    assert gene_start == 32663078, "Wrong start for KIAA1328: %s" % (gene_start,)
    gene_end = df[KIAA1328_gene_mask].end.iloc[0]
    assert gene_end == 32663157, "Wrong end for KIAA1328: %s" % (gene_end,)
    gene_strand = df[KIAA1328_gene_mask].strand.iloc[0]
    assert gene_strand == "+", "Wrong strand for KIAA1328: %s" % gene_strand


def test_create_missing_features():
    assert "gene" not in set(GTF_DATAFRAME["feature"]), (
        "Original GTF should not contain gene feature"
    )
    assert "transcript" not in set(GTF_DATAFRAME["feature"]), (
        "Original GTF should not contain transcript feature"
    )
    df_extra_features = create_missing_features(
        GTF_DATAFRAME,
        unique_keys={"gene": "gene_id", "transcript": "transcript_id"},
        extra_columns={
            "gene": {"gene_name"},
            "transcript": {"gene_id", "gene_name", "transcript_name"},
        },
    )
    _check_expanded_dataframe(df_extra_features)


# A gene row without a transcript_id, then exons of two transcripts. The gene
# row's empty transcript_id must never become a synthesized transcript.
GENE_AND_EXONS_GTF = "".join(
    "1\tsrc\t%s\t%d\t%d\t.\t+\t.\t%s\n" % row
    for row in [
        ("gene", 100, 500, 'gene_id "G1";'),
        ("exon", 100, 200, 'gene_id "G1"; transcript_id "T1";'),
        ("exon", 300, 500, 'gene_id "G1"; transcript_id "T1";'),
        ("exon", 150, 250, 'gene_id "G1"; transcript_id "T2";'),
    ]
)


def synthesized_transcript_spans(df):
    """Return sorted (transcript_id, start, end) tuples of df's transcript rows.

    Parameters
    ----------
    df : pandas.DataFrame
        Output of create_missing_features.

    Returns
    -------
    list of tuple
        One (transcript_id, start, end) tuple per transcript row, sorted.
    """
    transcripts = df[df["feature"] == "transcript"]
    return sorted(zip(transcripts["transcript_id"], transcripts["start"], transcripts["end"]))


def test_create_missing_features_on_filtered_frame():
    # Filtering leaves gaps in the index, which a positional row mask can't align to.
    df = parse_gtf_and_expand_attributes(StringIO(GENE_AND_EXONS_GTF))
    exons = df[df["feature"] == "exon"]
    assert list(exons.index) == [1, 2, 3]
    result = create_missing_features(exons, unique_keys={"transcript": "transcript_id"})
    assert synthesized_transcript_spans(result) == [("T1", 100, 500), ("T2", 150, 250)]


def test_create_missing_features_on_reverse_sorted_frame():
    # Reversing keeps every index label, so a positional mask would silently
    # select the wrong rows: the gene row instead of T2's exon.
    df = parse_gtf_and_expand_attributes(StringIO(GENE_AND_EXONS_GTF))
    reversed_df = df.iloc[::-1]
    assert list(reversed_df.index) == [3, 2, 1, 0]
    result = create_missing_features(reversed_df, unique_keys={"transcript": "transcript_id"})
    assert synthesized_transcript_spans(result) == [("T1", 100, 500), ("T2", 150, 250)]


def test_create_missing_features_skips_null_keys():
    df = parse_gtf_and_expand_attributes(StringIO(GENE_AND_EXONS_GTF))
    df.loc[df["transcript_id"] == "", "transcript_id"] = None
    assert df["transcript_id"].isna().sum() == 1
    result = create_missing_features(df, unique_keys={"transcript": "transcript_id"})
    assert synthesized_transcript_spans(result) == [("T1", 100, 500), ("T2", 150, 250)]


def test_create_missing_features_invalid_strict_mode():
    import pytest

    with pytest.raises(ValueError, match="strict must be one of"):
        create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "transcript_id"},
            strict="invalid",
        )


def test_create_missing_features_required_attributes_missing_column():
    import logging

    import pytest

    # Ensembl 54 style GTF has no exon_id column at all.
    best_effort = create_missing_features(
        GTF_DATAFRAME,
        unique_keys={"transcript": "transcript_id"},
        required_attributes_per_feature={"transcript": {"exon_id"}},
    )
    assert "transcript" not in set(best_effort["feature"])

    with pytest.raises(ValueError, match="exon_id"):
        create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "transcript_id"},
            strict="raise",
            required_attributes_per_feature={"transcript": {"exon_id"}},
        )

    records = []
    handler = logging.Handler()
    handler.emit = records.append
    gtf_logger = logging.getLogger("gtfparse.create_missing_features")
    gtf_logger.addHandler(handler)
    try:
        warned = create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "transcript_id"},
            strict="warn",
            required_attributes_per_feature={"transcript": {"exon_id"}},
        )
    finally:
        gtf_logger.removeHandler(handler)
    assert "transcript" not in set(warned["feature"])
    assert any("exon_id" in r.getMessage() for r in records)


def test_create_missing_features_required_attributes_per_group():
    import pytest

    mixed_gtf = "".join(
        "1\tsrc\t%s\t%d\t%d\t.\t+\t.\t%s\n" % row
        for row in [
            ("exon", 100, 200, 'gene_id "G1"; transcript_id "T_WITH_ID"; exon_id "E1";'),
            ("CDS", 120, 180, 'gene_id "G1"; transcript_id "T_WITH_ID";'),
            ("exon", 300, 400, 'gene_id "G1"; transcript_id "T_NO_ID";'),
        ]
    )
    df = parse_gtf_and_expand_attributes(StringIO(mixed_gtf))

    # best_effort + required_attributes synthesizes only the group with exon_id
    filtered = create_missing_features(
        df,
        unique_keys={"transcript": "transcript_id"},
        required_attributes_per_feature={"transcript": {"exon_id"}},
    )
    assert synthesized_transcript_spans(filtered) == [("T_WITH_ID", 100, 200)]

    # warn logs and skips the group without exon_id
    warned = create_missing_features(
        df,
        unique_keys={"transcript": "transcript_id"},
        strict="warn",
        required_attributes_per_feature={"transcript": {"exon_id"}},
    )
    assert synthesized_transcript_spans(warned) == [("T_WITH_ID", 100, 200)]

    # raise fails on T_NO_ID
    with pytest.raises(ValueError, match="T_NO_ID"):
        create_missing_features(
            df,
            unique_keys={"transcript": "transcript_id"},
            strict="raise",
            required_attributes_per_feature={"transcript": {"exon_id"}},
        )


def test_create_missing_features_strict_inconsistent_parent_metadata(caplog):
    import logging

    import pytest

    inconsistent_gtf = "".join(
        "%s\tsrc\texon\t%d\t%d\t.\t%s\t.\t%s\n" % row
        for row in [
            ("1", 100, 200, "+", 'gene_id "G_OK"; transcript_id "T_OK"; gene_name "GOOD";'),
            ("1", 300, 400, "+", 'gene_id "G_OK"; transcript_id "T_OK"; gene_name "GOOD";'),
            ("1", 500, 600, "+", 'gene_id "G_BAD"; transcript_id "T_STRAND"; gene_name "BAD1";'),
            ("1", 700, 800, "-", 'gene_id "G_BAD"; transcript_id "T_STRAND"; gene_name "BAD2";'),
        ]
    )
    df = parse_gtf_and_expand_attributes(StringIO(inconsistent_gtf))

    # Default best_effort synthesizes both and leaves ambiguous gene_name as None
    best_effort = create_missing_features(
        df,
        unique_keys={"transcript": "transcript_id"},
        extra_columns={"transcript": {"gene_name"}},
    )
    assert [tid for tid, _, _ in synthesized_transcript_spans(best_effort)] == ["T_OK", "T_STRAND"]
    bad_row = best_effort[
        (best_effort["feature"] == "transcript") & (best_effort["transcript_id"] == "T_STRAND")
    ]
    assert pd.isna(bad_row["gene_name"].iloc[0])

    # strict="warn" skips T_STRAND and warns
    with caplog.at_level(logging.WARNING, logger="gtfparse.create_missing_features"):
        warned = create_missing_features(
            df,
            unique_keys={"transcript": "transcript_id"},
            extra_columns={"transcript": {"gene_name"}},
            strict="warn",
        )
    assert synthesized_transcript_spans(warned) == [("T_OK", 100, 400)]
    assert any("T_STRAND" in rec.message for rec in caplog.records)

    # strict="raise" raises ValueError mentioning T_STRAND
    with pytest.raises(ValueError, match="T_STRAND"):
        create_missing_features(
            df,
            unique_keys={"transcript": "transcript_id"},
            extra_columns={"transcript": {"gene_name"}},
            strict="raise",
        )


def test_create_missing_features_strict_missing_columns_and_seqname(caplog):
    import logging

    import pytest

    # Missing groupby_key column: warn skips, best_effort/raise raises
    with caplog.at_level(logging.WARNING, logger="gtfparse.create_missing_features"):
        warned = create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "no_such_key"},
            strict="warn",
        )
    assert "transcript" not in set(warned["feature"])
    assert any("no_such_key" in rec.message for rec in caplog.records)

    with pytest.raises(ValueError, match="no_such_key"):
        create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "no_such_key"},
            strict="raise",
        )

    # Missing extra_columns column: warn skips, best_effort/raise raises
    caplog.clear()
    with caplog.at_level(logging.WARNING, logger="gtfparse.create_missing_features"):
        warned_extra = create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "transcript_id"},
            extra_columns={"transcript": {"no_such_col"}},
            strict="warn",
        )
    assert "transcript" not in set(warned_extra["feature"])
    assert any("no_such_col" in rec.message for rec in caplog.records)

    with pytest.raises(ValueError, match="no_such_col"):
        create_missing_features(
            GTF_DATAFRAME,
            unique_keys={"transcript": "transcript_id"},
            extra_columns={"transcript": {"no_such_col"}},
        )

    # Inconsistent seqname + missing extra column value inside group
    bad_gtf = "".join(
        "%s\tsrc\texon\t%d\t%d\t.\t+\t.\t%s\n" % row
        for row in [
            ("1", 100, 200, 'gene_id "G1"; transcript_id "T1"; gene_name "";'),
            ("2", 300, 400, 'gene_id "G1"; transcript_id "T1"; gene_name "";'),
        ]
    )
    bad_df = parse_gtf_and_expand_attributes(StringIO(bad_gtf))
    with pytest.raises(ValueError, match=r"inconsistent seqname.*missing extra column"):
        create_missing_features(
            bad_df,
            unique_keys={"transcript": "transcript_id"},
            extra_columns={"transcript": {"gene_name"}},
            strict="raise",
        )

    # Polars-like wrapper object exposing to_pandas()
    class _ToPandasWrapper:
        def __init__(self, frame):
            self._frame = frame

        def to_pandas(self):
            return self._frame

    wrapped_result = create_missing_features(
        _ToPandasWrapper(GTF_DATAFRAME),
        unique_keys={"transcript": "transcript_id"},
    )
    assert "transcript" in set(wrapped_result["feature"])


def test_create_missing_features_skips_existing_and_empty_syntheses():
    # Feature already present is left untouched
    df_with_gene = parse_gtf_and_expand_attributes(StringIO(GENE_AND_EXONS_GTF))
    unchanged = create_missing_features(
        df_with_gene,
        unique_keys={"gene": "gene_id"},
    )
    assert len(unchanged) == len(df_with_gene)

    # All candidate groups missing required attribute -> no synthesized rows
    skipped = create_missing_features(
        df_with_gene,
        unique_keys={"transcript": "transcript_id"},
        required_attributes_per_feature={"transcript": {"exon_id"}},
    )
    assert "transcript" not in set(skipped["feature"])
