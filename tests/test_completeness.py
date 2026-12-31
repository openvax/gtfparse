from io import StringIO
from pathlib import Path

import pandas as pd
import pytest

from gtfparse import attach_transcript_completeness, read_gtf, transcript_completeness

from .data import data_path


@pytest.mark.parametrize("required", [("cds",), ("start", "Start")])
def test_ambiguous_feature_flags_are_rejected(required):
    df = pd.DataFrame({"transcript_id": ["t"], "feature": ["CDS"]})
    with pytest.raises(ValueError, match="same flag"):
        transcript_completeness(df, required_features=required)
    with pytest.raises(ValueError, match="same flag"):
        attach_transcript_completeness(df, required_features=required)
    with pytest.raises(ValueError, match="same flag"):
        attach_transcript_completeness(
            df, required_features=required, completeness=transcript_completeness(df)
        )


MIXED_COMPLETENESS_GTF = "".join(
    "1\tsrc\t%s\t%d\t%d\t.\t+\t.\t%s\n" % row
    for row in [
        # Gene row without transcript_id
        ("gene", 100, 900, 'gene_id "G1";'),
        # Complete coding transcript (has CDS + start_codon + stop_codon)
        ("transcript", 100, 300, 'gene_id "G1"; transcript_id "T_COMPLETE";'),
        ("exon", 100, 300, 'gene_id "G1"; transcript_id "T_COMPLETE";'),
        ("CDS", 120, 270, 'gene_id "G1"; transcript_id "T_COMPLETE";'),
        ("start_codon", 120, 122, 'gene_id "G1"; transcript_id "T_COMPLETE";'),
        ("stop_codon", 271, 273, 'gene_id "G1"; transcript_id "T_COMPLETE";'),
        # Coding fragment missing stop_codon (like TAIR chr_patch_hapl_scaff)
        ("transcript", 400, 550, 'gene_id "G1"; transcript_id "T_NO_STOP";'),
        ("CDS", 410, 540, 'gene_id "G1"; transcript_id "T_NO_STOP";'),
        ("start_codon", 410, 412, 'gene_id "G1"; transcript_id "T_NO_STOP";'),
        # Coding fragment missing both start and stop codons
        ("CDS", 600, 700, 'gene_id "G1"; transcript_id "T_NO_CODONS";'),
        # Non-coding transcript (no CDS -> complete)
        ("transcript", 750, 850, 'gene_id "G1"; transcript_id "T_NONCODING";'),
        ("exon", 750, 850, 'gene_id "G1"; transcript_id "T_NONCODING";'),
    ]
)


def test_transcript_completeness_companion_dataframe():
    df = read_gtf(StringIO(MIXED_COMPLETENESS_GTF))
    summary = transcript_completeness(df)

    assert summary.index.name == "transcript_id"
    assert list(summary.index) == ["T_COMPLETE", "T_NO_STOP", "T_NO_CODONS", "T_NONCODING"]
    assert list(summary.columns) == [
        "has_cds",
        "has_start_codon",
        "has_stop_codon",
        "transcript_complete",
    ]

    assert summary.loc["T_COMPLETE"].to_dict() == {
        "has_cds": True,
        "has_start_codon": True,
        "has_stop_codon": True,
        "transcript_complete": True,
    }
    assert summary.loc["T_NO_STOP"].to_dict() == {
        "has_cds": True,
        "has_start_codon": True,
        "has_stop_codon": False,
        "transcript_complete": False,
    }
    assert summary.loc["T_NO_CODONS"].to_dict() == {
        "has_cds": True,
        "has_start_codon": False,
        "has_stop_codon": False,
        "transcript_complete": False,
    }
    assert summary.loc["T_NONCODING"].to_dict() == {
        "has_cds": False,
        "has_start_codon": False,
        "has_stop_codon": False,
        "transcript_complete": True,
    }


def test_read_gtf_flag_incomplete_transcripts():
    default_df = read_gtf(StringIO(MIXED_COMPLETENESS_GTF))
    assert "transcript_complete" not in default_df.columns
    assert "has_start_codon" not in default_df.columns
    assert "has_stop_codon" not in default_df.columns

    flagged = read_gtf(StringIO(MIXED_COMPLETENESS_GTF), flag_incomplete_transcripts=True)
    assert {"has_start_codon", "has_stop_codon", "transcript_complete"}.issubset(flagged.columns)

    # Gene row without transcript_id has NA completeness flags
    gene_row = flagged.loc[flagged["feature"] == "gene"].iloc[0]
    assert pd.isna(gene_row["has_start_codon"])
    assert pd.isna(gene_row["has_stop_codon"])
    assert pd.isna(gene_row["transcript_complete"])

    # Every row for T_COMPLETE is complete
    complete_rows = flagged.loc[flagged["transcript_id"] == "T_COMPLETE"]
    assert complete_rows["has_start_codon"].all()
    assert complete_rows["has_stop_codon"].all()
    assert complete_rows["transcript_complete"].all()

    # Every row for T_NO_STOP has start_codon=True, stop_codon=False, complete=False
    no_stop_rows = flagged.loc[flagged["transcript_id"] == "T_NO_STOP"]
    assert no_stop_rows["has_start_codon"].all()
    assert not no_stop_rows["has_stop_codon"].any()
    assert not no_stop_rows["transcript_complete"].any()

    # Non-coding transcript is complete even without start/stop codons
    noncoding_rows = flagged.loc[flagged["transcript_id"] == "T_NONCODING"]
    assert not noncoding_rows["has_start_codon"].any()
    assert not noncoding_rows["has_stop_codon"].any()
    assert noncoding_rows["transcript_complete"].all()


def test_read_gtf_flag_incomplete_transcripts_with_usecols():
    flagged = read_gtf(
        StringIO(MIXED_COMPLETENESS_GTF),
        usecols=["seqname", "gene_id"],
        flag_incomplete_transcripts=True,
    )
    assert list(flagged.columns) == [
        "seqname",
        "gene_id",
        "has_start_codon",
        "has_stop_codon",
        "transcript_complete",
    ]
    assert int((flagged["transcript_complete"] == False).sum()) == 4  # noqa: E712


def test_read_gtf_flag_incomplete_transcripts_requires_expanded_attributes():
    with pytest.raises(ValueError, match="expand_attribute_column=True"):
        read_gtf(
            StringIO(MIXED_COMPLETENESS_GTF),
            expand_attribute_column=False,
            flag_incomplete_transcripts=True,
        )


def test_transcript_completeness_empty_and_no_transcript_id():
    gene_only_gtf = '1\tsrc\tgene\t100\t200\t.\t+\t.\tgene_id "G1";\n'
    df = read_gtf(StringIO(gene_only_gtf))
    summary = transcript_completeness(df)
    assert len(summary) == 0
    assert list(summary.columns) == [
        "has_cds",
        "has_start_codon",
        "has_stop_codon",
        "transcript_complete",
    ]
    attached = attach_transcript_completeness(df)
    assert pd.isna(attached["transcript_complete"].iloc[0])


def test_transcript_completeness_edge_cases():
    # Missing feature column raises ValueError
    with pytest.raises(ValueError, match="feature"):
        transcript_completeness(pd.DataFrame({"transcript_id": ["T1"]}))

    # All-empty transcript_id column returns empty summary
    df_empty_tids = pd.DataFrame({"feature": ["gene", "exon"], "transcript_id": ["", None]})
    summary = transcript_completeness(df_empty_tids)
    assert len(summary) == 0

    # Polars-like object exposing to_pandas() works in both helpers
    class _ToPandasWrapper:
        def __init__(self, frame):
            self._frame = frame

        def to_pandas(self):
            return self._frame

    base = read_gtf(StringIO(MIXED_COMPLETENESS_GTF))
    wrapped_summary = transcript_completeness(_ToPandasWrapper(base))
    assert wrapped_summary.loc["T_COMPLETE", "transcript_complete"]
    wrapped_attached = attach_transcript_completeness(_ToPandasWrapper(base))
    assert "transcript_complete" in wrapped_attached.columns


@pytest.mark.parametrize("name", ["transcript_complete", "has_start_codon", "has_stop_codon"])
def test_flags_preserve_existing_attributes(name):
    row = f'1\t.\ttranscript\t1\t5\t.\t+\t.\ttranscript_id "t"; {name} "source";\n'
    with pytest.raises(ValueError, match=name):
        read_gtf(StringIO(row), flag_incomplete_transcripts=True)
    assert read_gtf(StringIO(row))[name][0] == "source"


@pytest.mark.parametrize("features", [None, {"exon"}, {"CDS"}, {"transcript"}, {"gene"}, {"UTR"}])
def test_read_gtf_features_preserves_transcript_completeness_flags(features):
    full = read_gtf(StringIO(MIXED_COMPLETENESS_GTF), flag_incomplete_transcripts=True)
    expected = (
        full
        if features is None
        else full.loc[full["feature"].isin(features)].reset_index(drop=True)
    )
    actual = read_gtf(
        StringIO(MIXED_COMPLETENESS_GTF),
        features=features,
        flag_incomplete_transcripts=True,
    )
    flag_cols = ["has_start_codon", "has_stop_codon", "transcript_complete"]
    assert len(actual) == len(expected)
    pd.testing.assert_frame_equal(actual[flag_cols], expected[flag_cols])
    if len(actual):
        assert actual["feature"].tolist() == expected["feature"].tolist()


def test_read_gtf_features_completeness_with_usecols_aliases_and_progress():
    rows = [
        ("complete", "exon", 1, 12, 'gene_id "g"; tx "complete"; exon_only "e1";'),
        ("complete", "CDS", 1, 9, 'gene_id "g"; tx "complete"; cds_only "c1";'),
        ("complete", "start_codon", 1, 3, 'gene_id "g"; tx "complete";'),
        ("complete", "stop_codon", 10, 12, 'gene_id "g"; tx "complete";'),
        ("partial", "exon", 21, 32, 'gene_id "g"; tx "partial"; exon_only "e2";'),
        ("partial", "CDS", 21, 29, 'gene_id "g"; tx "partial"; cds_only "c2";'),
        ("partial", "start_codon", 21, 23, 'gene_id "g"; tx "partial";'),
    ]
    gtf = "".join(
        f"1\tsrc\t{feat}\t{start}\t{end}\t.\t+\t{('.' if feat == 'exon' else '0')}\t{attrs}\n"
        for _, feat, start, end, attrs in rows
    )
    events = []
    exons = read_gtf(
        StringIO(gtf),
        features=iter(["exon"]),
        usecols=iter(["transcript_id", "exon_only"]),
        attribute_aliases={"tx": "transcript_id"},
        flag_incomplete_transcripts=True,
        progress_callback=lambda *event: events.append(event),
    )
    assert list(exons.columns) == [
        "transcript_id",
        "exon_only",
        "has_start_codon",
        "has_stop_codon",
        "transcript_complete",
    ]
    assert dict(zip(exons["transcript_id"], exons["transcript_complete"])) == {
        "complete": True,
        "partial": False,
    }
    assert events == [
        ("read", 0, None),
        ("read", 2, 2),
        ("attributes", 0, 2),
        ("attributes", 2, 2),
        ("convert", 0, None),
        ("convert", 2, 2),
    ]
    # Attributes only on CDS rows do not leak into an exon-only read.
    exons_all_cols = read_gtf(
        StringIO(gtf),
        features={"exon"},
        attribute_aliases={"tx": "transcript_id"},
        flag_incomplete_transcripts=True,
    )
    assert "cds_only" not in exons_all_cols.columns
    assert "exon_only" in exons_all_cols.columns

    # Precomputed completeness summary can also be attached directly to a slice.
    full = read_gtf(StringIO(MIXED_COMPLETENESS_GTF))
    summary = transcript_completeness(full)
    exon_slice = full.loc[full["feature"] == "exon"].reset_index(drop=True)
    attached = attach_transcript_completeness(exon_slice, completeness=summary)
    assert dict(zip(attached["transcript_id"], attached["transcript_complete"])) == {
        "T_COMPLETE": True,
        "T_NONCODING": True,
    }


@pytest.mark.parametrize(
    "labels",
    [{"coding": "CDS"}, {"start": "start_codon", "stop": "stop_codon"}],
)
@pytest.mark.parametrize(
    "features", [{"transcript"}, {"transcript", "CDS", "start_codon", "stop_codon"}]
)
def test_filtered_completeness_uses_converted_features(labels, features):
    source = MIXED_COMPLETENESS_GTF
    for raw, converted in labels.items():
        source = source.replace(f"\t{converted}\t", f"\t{raw}\t")
    actual = read_gtf(
        StringIO(source),
        features=features,
        column_converters={"feature": lambda value: labels.get(value, value)},
        flag_incomplete_transcripts=True,
    )
    # A converted label can supply evidence without selecting that row for output.
    assert set(actual.feature) == features - set(labels.values())
    transcripts = actual.loc[actual.feature == "transcript"].set_index("transcript_id")
    assert transcripts.transcript_complete.to_dict() == {
        "T_COMPLETE": True,
        "T_NO_STOP": False,
        "T_NONCODING": True,
    }


@pytest.mark.parametrize(
    "exon_id, other_id, other_feature",
    [
        ("tx", "transcript_id", "CDS"),
        ("transcript_id", "tx", "CDS"),
        ("tx", "transcript_id", "transcript"),
        ("tx", "preferred", "CDS"),
    ],
)
def test_filtered_completeness_resolves_transcript_aliases_across_rows(
    exon_id, other_id, other_feature
):
    source = (
        f'1\tsrc\texon\t1\t12\t.\t+\t.\t{exon_id} "t";\n'
        f'1\tsrc\t{other_feature}\t1\t12\t.\t+\t.\t{other_id} "t"; hidden "x";\n'
    )
    options = {
        "attribute_aliases": {"preferred": "transcript_id", "tx": "transcript_id"},
        "flag_incomplete_transcripts": True,
    }
    full = read_gtf(StringIO(source), **options)
    exon = read_gtf(StringIO(source), features="exon", **options)
    pd.testing.assert_frame_equal(exon, full.iloc[:1].drop(columns="hidden"))


def test_ensembl_exons_match_full_read_after_normalizing_feature_and_id():
    path = Path(data_path("ensembl_grch37.head.gtf"))
    columns = ["feature", "transcript_id", "start"]
    full = read_gtf(path, usecols=columns, flag_incomplete_transcripts=True)
    source = (
        path.read_text().replace("\tstart_codon\t", "\tstart\t").replace('transcript_id "', 'tx "')
    )
    exons = read_gtf(
        StringIO(source),
        features="exon",
        usecols=iter(columns),
        attribute_aliases={"tx": "transcript_id"},
        column_converters={"feature": lambda value: "start_codon" if value == "start" else value},
        flag_incomplete_transcripts=True,
    )
    expected = full.loc[full.feature == "exon"].reset_index(drop=True)
    assert expected.has_start_codon.any()
    pd.testing.assert_frame_equal(exons, expected)
