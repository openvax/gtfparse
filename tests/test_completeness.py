from io import StringIO

import pandas as pd
import pytest

from gtfparse import attach_transcript_completeness, read_gtf, transcript_completeness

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


@pytest.mark.parametrize("features", [{"transcript"}, {"CDS"}, {"gene", "exon"}, set()])
def test_feature_selection_preserves_transcript_flags(features):
    columns = ["feature", "has_start_codon", "has_stop_codon", "transcript_complete"]
    options = {"flag_incomplete_transcripts": True, "usecols": ["feature"]}
    full = read_gtf(StringIO(MIXED_COMPLETENESS_GTF), **options)
    expected = full.loc[full["feature"].isin(features), columns].reset_index(drop=True)
    events = []
    selected = read_gtf(
        StringIO(MIXED_COMPLETENESS_GTF),
        features=features,
        progress_callback=lambda *event: events.append(event),
        **options,
    )
    pd.testing.assert_frame_equal(selected, expected, check_categorical=False)
    for stage in ("read", "attributes", "convert"):
        assert [event for event in events if event[0] == stage][-1] == (
            stage,
            len(expected),
            len(expected),
        )


def test_filtered_flags_with_aliased_transcript_ids_and_feature_converter():
    source = MIXED_COMPLETENESS_GTF.replace("transcript_id", "tx").replace("\tCDS\t", "\tcoding\t")
    options = {
        "attribute_aliases": {"tx": "transcript_id"},
        "column_converters": {"feature": lambda name: "CDS" if name == "coding" else name},
        "flag_incomplete_transcripts": True,
        "usecols": ["feature"],
    }
    selected = read_gtf(StringIO(source), features={"coding"}, **options)
    assert selected["feature"].tolist() == ["CDS"] * 3
    assert selected["transcript_complete"].tolist() == [True, False, False]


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
