import pytest

from mutalyzer.errors import partial_selector
from mutalyzer.mapper import _partial_selector_error, map_description

from .commons import code_in, monkey_patches

TEST_SET = [
    (
        # Transcript to same transcript.
        ("NM_003002.2:c.274G>T", "NM_003002.2"),
        "NM_003002.2:c.274G>T",
    ),
    (
        # Transcript to same transcript.
        ("NM_003002.4:c.274G>T", "NM_003002.4"),
        "NM_003002.4:c.274G>T",
    ),
    (
        # Transcript to NG with transcript slice.
        ("NM_003002.2:c.274G>T", "NG_012337.1", "NM_003002.2", "transcript", False),
        "NG_012337.1(NM_003002.2):c.[274G>T;*824A[18]]",
    ),
    (
        # Transcript to NG with transcript slice with filtering.
        ("NM_003002.2:c.274G>T", "NG_012337.1", "NM_003002.2", "transcript", True),
        "NG_012337.1(NM_003002.2):c.274G>T",
    ),
    (
        # Transcript to NG with transcript slice updated version.
        ("NM_003002.2:c.-31del", "NG_012337.3", "NM_003002.4", "transcript", False),
        # "NG_012337.3(NM_003002.4):c.[-35_-34ins-60_-42;-31_-30insCCGGGT;*824A[18]]",
        "NG_012337.3(NM_003002.4):c.[-35_-34insTGGGAATTGTCGCCTAAGT;-31_-30insCCGGGT;*824A[18]]",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.[171del;274G>T]",
            "NG_012337.1",
            "NM_003002.2",
            "transcript",
            False,
        ),
        "NG_012337.1(NM_003002.2):c.[-60_-35del;171del;274G>T]",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.[171del;274G>T]",
            "NG_012337.1",
            "NM_003002.2",
            "transcript",
            True,
        ),
        "NG_012337.1(NM_003002.2):c.[171del;274G>T]",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.[171del;274G>T]",
            "NG_012337.1",
            "NM_003002.2",
            "gene",
            False,
        ),
        "NG_012337.1(NM_003002.2):c.[-60_-35del;171del;274G>T]",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.[171del;274G>T]",
            "NG_012337.1",
            "NM_003002.2",
            "gene",
            True,
        ),
        "NG_012337.1(NM_003002.2):c.[171del;274G>T]",
    ),
    (
        # Reverse strand.
        ("NM_012459.2:c.-20del", "NG_012337.1", "NM_012459.2", "transcript", False),
        # "NG_012337.1(NM_012459.2):c.-20del",
        "NG_012337.1(NM_012459.2):c.-21_-20G[1]",
    ),
    (
        # Reverse strand.
        ("NM_012459.2:c.-20del", "NG_012337.1", "NM_012459.2", "transcript", True),
        "NG_012337.1(NM_012459.2):c.-21_-20G[1]",
    ),
    # Too slow for the algebra extractor.
    # (
    #     # Reverse strand.
    #     ("NG_012337.1(NM_012459.2):c.-20del", "NG_012337.3", "NM_012459.4", None, True),
    #     "NG_012337.3(NM_012459.4):c.-66_-65G[1]",
    # ),
    # (
    #     # Reverse strand.
    #     ("NM_012459.2:c.-20del", "NG_012337.1", "NM_012459.2", None, False),
    #     "NG_012337.1(NM_012459.2):c.[-11025_-30del;-20del;129+5_133del;*496_*3448delinsA]",
    # ),
    # (
    #     # Reverse strand.
    #     (
    #         "NG_012337.1(NM_012459.2):c.-20del",
    #         "NG_012337.3",
    #         "NM_012459.4",
    #         None,
    #         False,
    #     ),
    #     "NG_012337.3(NM_012459.4):c.[-34907_-11072del;-65del]",
    # ),
    # (
    #     ("NM_003002.4:c.[171del;274G>T]", "NG_012337.3", None, "gene", False),
    #     "NG_012337.3:g.[4_5029del;5114_6010del;6128_7022delinsC;7125G>T;7167_12959del;13949_39784del]",
    # ),
    # (
    #     ("NM_003002.4:c.[171del;274G>T]", "NG_012337.3", None, "transcript", False),
    #     "NG_012337.3:g.[4_5029del;5114_6010del;6128_7022delinsC;7125G>T;7167_12959del;13949_39784del]",
    # ),
    # (
    #     ("NM_003002.2:c.30del", "GRCH38", "NM_003002.4", "gene", False),
    #     "NC_000011.10(NM_003002.4):c.[-60_-35dup;31del;52+1_53-1del;169+1_170-1del;314+2_315del;*824A[18]]",
    # ),
    # (
    #     ("NM_003002.4:c.274G>T", "NG_012337.3", None, "transcript", True),
    #     "NG_012337.3:g.7125G>T",
    # ),
    (
        ("NM_012459.4:c.=", "NM_012459.2", None, None, False),
        # "NM_012459.2:c.[-29_13del;*496del]",
        "NM_012459.2:c.[-29_13del;*479_*496A[17]]",
    ),
    (
        ("NM_012459.4:c.=", "NM_012459.2", None, "transcript", False),
        "NM_012459.2:c.-29_13del",
    ),
    (
        ("NM_012459.4:c.=", "NM_012459.2", "NM_012459.2", "transcript", False),
        "NM_012459.2:c.-29_13del",
    ),
    (
        ("NM_012459.2:c.=", "NM_012459.4", None, None, False),
        # "NM_012459.4:c.[-33_-32insAGTCGAGAGGCGGTGCACACCCGTCGCGCATGCGCAAACACA;*495dup]",
        "NM_012459.4:c.[-33_-32insAGTCGAGAGGCGGTGCACACCCGTCGCGCATGCGCAAACACA;*479_*495A[18]]",
    ),
    (
        ("NM_012459.2:c.=", "NM_012459.4", None, "transcript", False),
        "NM_012459.4:c.-33_-32insAGTCGAGAGGCGGTGCACACCCGTCGCGCATGCGCAAACACA",
    ),
    (
        ("NM_012459.2:c.=", "NM_012459.4", "NM_012459.4", "transcript", False),
        "NM_012459.4:c.-33_-32insAGTCGAGAGGCGGTGCACACCCGTCGCGCATGCGCAAACACA",
    ),
    (
        ("NG_012337.1(NM_012459.2):c.130G>A", "NM_012459.2", None, "transcript", False),
        "NM_012459.2:c.130G>A",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.130G>A",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
        ),
        "NM_012459.2:c.130G>A",
    ),
    (
        ("NM_012459.2:c.130G>A", "NG_012337.1", "NM_012459.2", "transcript", False),
        "NG_012337.1(NM_012459.2):c.130G>A",
    ),
    (
        ("NG_012337.3(NM_003002.4):c.274G>T", "NM_003002.4", None, "transcript", False),
        "NM_003002.4:c.274G>T",
    ),
    (
        ("NM_003002.2:c.-31del", "NG_012337.3", "NM_003002.4", "transcript", True),
        # "NG_012337.3(NM_003002.4):c.[-35_-34ins-60_-42;-31_-30insCCGGGT]",
        "NG_012337.3(NM_003002.4):c.[-35_-34insTGGGAATTGTCGCCTAAGT;-31_-30insCCGGGT]",
    ),
    (
        ("NM_178172.3:c.45_48dup", "NM_178172.6", None, "transcript", True),
        "NM_178172.6:c.41delinsGCGGG",
    ),
    (
        ("NM_178172.6:c.41delinsGCGGG", "NM_178172.3", None, "transcript", True),
        "NM_178172.3:c.41_48GCGG[3]",
    ),
    (
        ("NM_003002.2:c.-31del", "NC_000011.10", "NM_003002.4", "transcript", False),
        # "NC_000011.10(NM_003002.4):c.[-35_-34ins-60_-42;-31_-30insCCGGGT;*824A[18]]",
        "NC_000011.10(NM_003002.4):c.[-35_-34insTGGGAATTGTCGCCTAAGT;-31_-30insCCGGGT;*824A[18]]",
    ),
    (
        ("NM_003002.2:c.-31del", "GRCH38", "NM_003002.4"),
        "NC_000011.10(NM_003002.4):c.[-35_-34insTGGGAATTGTCGCCTAAGT;-31_-30insCCGGGT;*824A[18]]",
    ),
    (
        ("NM_003002.4:c.-31del", "GRCH38"),
        # "NC_000011.10(NM_003002.4):c.-31del",
        "NC_000011.10(NM_003002.4):c.-32_-31T[1]",
    ),
    (
        ("NM_003002.2:c.30del", "GRCH38", "NM_003002.4", "transcript", True),
        "NC_000011.10(NM_003002.4):c.29_31T[2]",
    ),
    # Too slow for the algebra extractor.
    # (
    #     ("NM_003002.2:c.30del", "GRCH38", "NM_003002.4", "gene", True),
    #     "NC_000011.10(NM_003002.4):c.29_31T[2]",
    # ),
    (
        ("NM_003002.4:c.30del", None, None, None, True),
        "NC_000011.10(NM_003002.4):c.29_31T[2]",
    ),
    (
        # Transcript to a selector: its slice by default (the website example).
        ("NM_003002.2:c.274G>T", "NG_012337.3", "NM_003002.4", None, True),
        "NG_012337.3(NM_003002.4):c.274G>T",
    ),
]


@pytest.mark.parametrize("input_params, correct_output", TEST_SET)
def test_mapper(input_params, correct_output):
    assert map_description(*input_params)["mapped_description"] == correct_output


TEST_ERROR = [
    (
        ("NM_003002.2:c.-31del", "NG_012337.3", "NM_003002.2", "transcript", True),
        "ENOSELECTORFOUND",
        "input",
    ),
    (
        (
            "NM_003002.2:c.274G>T",
            "NG_012337.3",
            "NM_003002.4",
            "transcript",
            True,
            1000,
        ),
        "ESEQUENCELENGTH",
        "input",
    ),
    (
        ("NG_012337.3(NM_003002.4):c.274G>T", "NM_003002.4", None, None, False, 10000),
        "ESEQUENCELENGTH",
        "input",
    ),
    # Too long
    # (
    #     (
    #         "NG_012337.3(NM_003002.4):c.[-2000del;52_53del;168_169+10del;170-2_170del;171del;274G>T]",
    #         "NG_012337.1",
    #         "NM_003002.2",
    #         "gene",
    #         False,
    #         10000,
    #     ),
    #     "ELOCATIONSLICE",
    #     "input",
    # ),
    # (
    #     (
    #         "NG_012337.3(NM_003002.4):c.[52_53del;168_169+10del;170-2_170del;171del;274G>T]",
    #         "NG_012337.1",
    #         "NM_003002.2",
    #         "transcript",
    #         False,
    #         10000,
    #     ),
    #     "ELOCATIONSLICE",
    #     "input",
    # ),
    # (
    #     (
    #         "NG_012337.3(NM_003002.4):c.[52_53del;168_169+10del;170-2_170del;171del;274G>T]",
    #         "NG_012337.1",
    #         "NM_003002.2",
    #         "transcr",
    #         False,
    #         10000,
    #     ),
    #     "ESLICEOPTION",
    #     "input",
    # ),
    (
        (
            "NG_012337.3:g.7125G>T",
            "NM_003002.4",
            None,
            None,
            False,
            100000,
        ),
        "ELENGTHSDIFFERENCE",
        "input",
    ),
    (
        (
            "NG_012337.3:g.7125G>T",
            "NM_003002.4",
            None,
            "gene",
            False,
            100000,
        ),
        "ELENGTHSDIFFERENCE",
        "input",
    ),
    (
        (
            "NG_012337.3:g.7125G>T",
            "NM_003002.4",
            None,
            "transcript",
            False,
            100000,
        ),
        "ELENGTHSDIFFERENCE",
        "input",
    ),
    (
        # insertion between two exons in mRNA -> a large deletion
        (
            "NM_003002.4:c.52_53insA",
            "NG_012337.3",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "EINSERTIONRANGE",
        "output",
    ),
    (
        (
            "NM_003002.4:c.169_170insA",
            "NG_012337.3",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "EINSERTIONRANGE",
        "output",
    ),
    (
        (
            "NM_003002.4:c.314_315insA",
            "NG_012337.3",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "EINSERTIONRANGE",
        "output",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.129_130insA",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "EINSERTIONRANGE",
        "input",
    ),
    (
        # Reverse strand.
        (
            "NM_012459.2:c.129_130insA",
            "NG_012337.1",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "EINSERTIONRANGE",
        "output",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.52+1del",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.52+1_52+2del",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.52+1_52+2insAA",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.53-1del",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.53-2_53-1insAA",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.53-2_53-1del",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.52_52+1insAA",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        (
            "NG_012337.3(NM_003002.4):c.53-1_53insAA",
            "NM_003002.4",
            "NM_003002.4",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.129+1del",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.129_129+1del",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.128_129+1del",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
    (
        # Reverse strand.
        (
            "NG_012337.1(NM_012459.2):c.130-1del",
            "NM_012459.2",
            "NM_012459.2",
            "transcript",
            False,
            100000,
        ),
        "ELOCATIONSLICE",
        "input",
    ),
]


@pytest.mark.parametrize("input_params, error_code, source", TEST_ERROR)
def test_mapper_error(input_params, error_code, source):
    assert code_in(error_code, map_description(*input_params)["errors"])
    assert map_description(*input_params)["source"] == source


def test_mapper_assembly_partial_on_chromosome(monkeypatch):
    # Not the chromosome, since the transcript is partial there (e.g., a fix patch instead).
    monkeypatch.setattr(
        "mutalyzer.mapper.get_chromosome_from_selector", lambda a_id, s_id: "NG_012337.3"
    )
    output = map_description("NM_003002.4:c.-31del", "GRCH38")
    assert output["mapped_description"] == "NG_012337.3(NM_003002.4):c.-32_-31T[1]"


def test_mapper_partial_selector_options(monkeypatch):
    # The input mapped onto the reference the selector is not partial on, not the mapped
    # description with its reference swapped (NM_018195.3 is partial on NG_012337.1).
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references",
        lambda transcript_id: [{"id": "NC_000011.10", "assemblies": ["GRCh38"]}],
    )
    calls = []
    monkeypatch.setattr(
        "mutalyzer.mapper.map_description",
        lambda *args: calls.append(args) or {"mapped_description": "NC_000011.10(NM_018195.3):c.1del"},
    )
    error = map_description("NG_012337.1:g.200del", "NG_012337.1", "NM_018195.3")["errors"][0]
    assert error["code"] == "EPARTIALSELECTOR"
    assert calls == [("NG_012337.1:g.200del", "NC_000011.10", "NM_018195.3", "transcript", False)]
    assert error["options"] == ["NC_000011.10(NM_018195.3):c.1del"]


def test_mapper_partial_selector_assembly(monkeypatch):
    # Onto GRCh37, where NM_182705.3 is partial on all its sequences: no options on GRCh38.
    monkeypatch.setattr(
        "mutalyzer.mapper.get_transcript_references",
        lambda transcript_id: [
            {"id": "NC_000017.10", "assemblies": ["GRCh37"], "partial": True},
            {"id": "NW_003315951.1", "assemblies": ["GRCh37"], "partial": True},
            {"id": "NW_017363817.1", "assemblies": ["GRCh38"]},
        ],
    )
    monkeypatch.setattr("mutalyzer.mapper.map_description", lambda *args: pytest.fail("mapped"))
    references = [{"id": "NW_017363817.1", "assemblies": ["GRCh38"], "tag": "MANE Select"}]
    error = partial_selector(
        "NC_000017.10", "NM_182705.3", references, ["NW_017363817.1(NM_182705.3):c.-1_1insA"],
        ("reference", "selector", "id"),
    )
    error = _partial_selector_error(error, "NM_182705.3:c.8G>A", True, "GRCH37")
    assert error["details"] == (
        "`NM_182705.3` is partial on all GRCh37 sequences it is annotated on (`NC_000017.10`,"
        " `NW_003315951.1`) in the NCBI annotation. It is not partial on NW_017363817.1 (GRCh38,"
        " MANE Select)."
    )
    assert "options" not in error
    assert error["non_partial_references"] == references
