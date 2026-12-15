import json

import pytest
from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import _chromosome_ids

from mutalyzer.description import Description
from mutalyzer.normalizer import normalize
from mutalyzer.reference import get_selector_feature_model

from .commons import code_in, monkey_patches
from .variants_set import TESTS_ALL


def get_tests(tests, t_type):
    output = []
    for test in tests:
        if test.get("to_test") and test.get(t_type):
            output.append((test["input"], test[t_type]))
    return output


def get_coding_protein_equivalent(tests):
    output = []
    for test in tests:
        if test.get("to_test") and test.get("coding_protein_descriptions"):
            for pair in test["coding_protein_descriptions"]:
                if len(pair) == 2:
                    output.append(pair)
    return output


def get_tests_rna_protein(tests):
    output = []
    for test in tests:
        if test.get("rna_description") and test.get("protein_description"):
            output.append((test["rna_description"], test["protein_description"]))
    return output


@pytest.mark.parametrize(
    "input_description, normalized", get_tests(TESTS_ALL, "normalized")
)
def test_normalize(input_description, normalized):
    d = normalize(input_description)
    assert d["normalized_description"] == normalized


@pytest.mark.parametrize("input_description, genomic", get_tests(TESTS_ALL, "genomic"))
def test_genomic(input_description, genomic):
    d = normalize(input_description)
    if d["equivalent_descriptions"].get("g"):
        assert d["equivalent_descriptions"]["g"][0]["description"] == genomic


@pytest.mark.parametrize(
    "input_description, equivalent_descriptions",
    get_tests(TESTS_ALL, "equivalent_descriptions"),
)
def test_equivalent_descriptions(input_description, equivalent_descriptions):
    d = normalize(input_description)
    assert d["equivalent_descriptions"] == equivalent_descriptions


@pytest.mark.parametrize("input_description, gene_id", get_tests(TESTS_ALL, "gene_id"))
def test_gene_id(input_description, gene_id):
    d = normalize(input_description)
    assert d["gene_id"] == gene_id


@pytest.mark.parametrize(
    "input_description, selector_short", get_tests(TESTS_ALL, "selector_short")
)
def test_selector_short(input_description, selector_short):
    d = normalize(input_description)
    assert d["selector_short"] == selector_short


@pytest.mark.parametrize(
    "input_description, coding", get_tests(TESTS_ALL, "coding_protein_descriptions")
)
def test_coding(input_description, coding):
    d = normalize(input_description)
    coding = [c[0] for c in coding]
    if d["equivalent_descriptions"].get("c"):
        name_check_coding = [
            c["description"] for c in d["equivalent_descriptions"]["c"]
        ]
    assert set(coding).issubset(set(name_check_coding))


@pytest.mark.parametrize(
    "input_description, protein_description",
    get_tests(TESTS_ALL, "protein_description"),
)
def test_protein(input_description, protein_description):

    normalized_output = normalize(input_description)
    normalizer_protein = normalized_output["protein"]["description"]

    assert normalizer_protein == protein_description


@pytest.mark.parametrize(
    "coding_description, protein_description",
    get_coding_protein_equivalent(TESTS_ALL),
)
def test_protein_equivalent(coding_description, protein_description):
    normalized_output = normalize(coding_description)
    normalizer_protein = normalized_output["protein"]["description"]
    assert normalizer_protein == protein_description


@pytest.mark.parametrize(
    "rna_description, protein_description",
    get_tests_rna_protein(TESTS_ALL),
)
def test_rna_protein(rna_description, protein_description):

    normalized_output = normalize(rna_description)
    normalizer_protein = normalized_output["protein"]["description"]

    assert normalizer_protein == protein_description


@pytest.mark.parametrize(
    "input_description, rna_description",
    get_tests(TESTS_ALL, "rna_description"),
)
def test_rna(input_description, rna_description):

    normalized_output = normalize(input_description)
    normalized_rna = normalized_output["rna"]["description"]

    assert normalized_rna == rna_description


@pytest.mark.parametrize("input_description, codes", get_tests(TESTS_ALL, "errors"))
def test_errors(input_description, codes):
    assert [error["code"] for error in normalize(input_description)["errors"]] == codes


@pytest.mark.parametrize("input_description, codes", get_tests(TESTS_ALL, "infos"))
def test_infos(input_description, codes):
    assert [info["code"] for info in normalize(input_description)["infos"]] == codes


@pytest.mark.parametrize(
    "description, sequence, normalized",
    [
        ("1A>T", "A", "1A>T"),
        ("1A>T", "AA", "1A>T"),
        ("2del", "AAAT", "1_3A[2]"),
        ("[2del]", "AAAT", "1_3A[2]"),
        ("[1del;2del]", "AAAT", "1_3A[1]"),
        ("1_2insNG_012337.1:g.100", "AAAT", "1_2insT"),
        ("[9dup;14_15insCCTCT]", "CTCTCTCTCTCTCTTG", "10delins[CT[3];C]"),
        ("10delinsCTCTCTC", "CTCTCTCTCTCTCTTG", "10delins[CT[3];C]"),
        ("[1_2del;5_10inv]", "CACACCCCCA", "3_10delinsTGGGGG"),
        ("[2_7del;8_34inv;35_36del]", "GTTCGCGGGGAAAGGAAAAAAGCCGCCGGGCAGGAAA", "[2_22delinsCCTGCCCGGCGGCTTTTTT;25delinsT[3];28_30del;33_37del]"),
    ],
)
def test_only_variants(description, sequence, normalized):
    assert (
        normalize(description, True, sequence)["normalized_description"] == normalized
    )


@pytest.mark.parametrize(
    "description, sequence, codes",
    [
        ("1C>T", "A", ["ESEQUENCEMISMATCH"]),
        ("1C>T", "AA", ["ESEQUENCEMISMATCH"]),
        ("2C>T", "AA", ["ESEQUENCEMISMATCH"]),
        ("1delC", "A", ["ESEQUENCEMISMATCH"]),
        ("1delC", "AA", ["ESEQUENCEMISMATCH"]),
        ("2delC", "AA", ["ESEQUENCEMISMATCH"]),
    ],
)
def test_only_variants_errors(description, sequence, codes):
    assert codes == [
        error["code"] for error in normalize(description, True, sequence)["errors"]
    ]


@pytest.mark.parametrize(
    "description, errors",
    [
        (
            "NM_003002.4:c.50+10del",
            [
                {
                    "code": "EINTRONIC",
                    "positions": {
                        "NM_003002.4": [
                            "50+10"
                        ]
                    },
                    "details": "Intronic position `50+10` was used with a non intronic reference sequence `NM_003002.4`.",
                    "options": [
                        {
                            "assembly_id": "GRCh38",
                            "description": "NC_000011.10(NM_003002.4):c.50+10del"
                        }
                    ],
                    "assemblies": {
                        "GRCh38": {
                            "NM_003002.4": {
                                "chr_id": "NC_000011.10",
                                "slices_differ": False
                            }
                        }
                    }
                }
            ],
        ),
        (
            "NM_003002.4:c.50+10_50+12del",
            [
                {
                    "code": "EINTRONIC",
                    "positions": {
                        "NM_003002.4": [
                            "50+10",
                            "50+12"
                        ]
                    },
                    "details": "Intronic positions `50+10`, `50+12` were used with a non intronic reference sequence `NM_003002.4`.",
                    "options": [
                        {
                            "assembly_id": "GRCh38",
                            "description": "NC_000011.10(NM_003002.4):c.50+10_50+12del"
                        }
                    ],
                    "assemblies": {
                        "GRCh38": {
                            "NM_003002.4": {
                                "chr_id": "NC_000011.10",
                                "slices_differ": False
                            }
                        }
                    }
                }
            ],
        ),
        (
            "NG_012337.3(NM_003002.4):c.274delinsNM_003002.4(SDHD):c.310+10",
            [
                {
                    "code": "EINTRONIC",
                    "positions": {
                        "NM_003002.4": [
                            "310+10"
                        ]
                    },
                    "details": "Intronic position `310+10` was used with a non intronic reference sequence `NM_003002.4`.",
                    "options": [
                        {
                            "assembly_id": "GRCh38",
                            "description": "NG_012337.3(NM_003002.4):c.274delinsNC_000011.10(NM_003002.4):c.310+10"
                        }
                    ],
                    "assemblies": {
                        "GRCh38": {
                            "NM_003002.4": {
                                "chr_id": "NC_000011.10",
                                "slices_differ": False
                            }
                        }
                    }
                }
            ],
        ),
        (
            "NM_024426.4:c.[52+5_52+10del;100delinsNM_003002.4:52+2;169+1delins52+10_52+15]",
            [
                {
                    "code": "EINTRONIC",
                    "positions": {
                        "NM_024426.4": [
                            "52+5",
                            "52+10",
                            "169+1",
                            "52+10",
                            "52+15"
                        ],
                        "NM_003002.4": [
                            "52+2"
                        ]
                    },
                    "details": "Intronic positions `52+5`, `52+10`, `169+1`, `52+10`, `52+15` were used with a non "
                               "intronic reference sequence `NM_024426.4`. Intronic position `52+2` was used with a "
                               "non intronic reference sequence `NM_003002.4`.",
                    "options": [
                        {
                            "assembly_id": "GRCh38",
                            "description": "NM_024426.4:c.[52+5_52+10del;100delinsNC_000011.10(NM_003002.4):c.52+2;169+1delins52+10_52+15]"
                        }
                    ],
                    "assemblies": {
                        "GRCh38": {
                            "NM_003002.4": {
                                "chr_id": "NC_000011.10",
                                "slices_differ": False
                            }
                        }
                    }
                }
            ]
                ,
        ),
        (
            "NG_012337.3(NM_003002.4):c.274delins[NM_003002.4(SDHD):c.310+10;NM_024426.4:c.100+50_100+55]",
            [
                {
                    "code": "EINTRONIC",
                    "positions": {
                        "NM_003002.4": [
                            "310+10"
                        ],
                        "NM_024426.4": [
                            "100+50",
                            "100+55"
                        ]
                    },
                    "details": "Intronic position `310+10` was used with a non intronic reference sequence "
                               "`NM_003002.4`. Intronic positions `100+50`, `100+55` were "
                               "used with a non intronic reference sequence `NM_024426.4`.",
                    "options": [
                        {
                            "assembly_id": "GRCh38",
                            "description": "NG_012337.3(NM_003002.4):c.274delins[NC_000011.10(NM_003002.4):c.310+10;NM_024426.4:c.100+50_100+55]"
                        }
                    ],
                    "assemblies": {
                        "GRCh38": {
                            "NM_003002.4": {
                                "chr_id": "NC_000011.10",
                                "slices_differ": False
                            }
                        }
                    }
                }
            ],
        ),
    ],
)
def test_intronic(monkeypatch, description, errors):
    def _get_chromosome_from_selector(assembly_id, ref_id):
        if assembly_id == "GRCh38" and ref_id in ["NM_003002.4", "NM_024426.4"]:
            return "NC_000011.10"
        if assembly_id == "GRCh37" and ref_id in ["NM_003002.4", "NM_024426.4"]:
            return "NC_000011.9"
        return None

    def _sequences_differ(r, s):
        if r == "NC_000011.10" and s in ["NM_003002.4", "NM_024426.4"]:
            return False
        elif r == "NC_000011.9" and s in ["NM_003002.4", "NM_024426.4"]:
            return False
        return True

    monkeypatch.setattr(
        "mutalyzer.description.get_chromosome_from_selector",
        _get_chromosome_from_selector,
    )
    monkeypatch.setattr(
        "mutalyzer.description._slices_differ",
        _sequences_differ,
    )
    assert (sorted(normalize(description)["errors"], key=lambda e: (e.get('code', ''), str(e.get('paths', [])))) ==
            sorted(errors, key=lambda e: (e.get('code', ''), str(e.get('paths', [])))))


def test_chromosome_name_options():
    error = normalize("chr11:g.100del")["errors"][0]
    human = {"taxon": "9606", "organism": "Homo sapiens (human)"}
    assert error["options"] == {
        "T2T": [{"chromosome_id": "NC_060935.1", "description": "NC_060935.1:g.100del", **human}],
        "GRCH38": [{"chromosome_id": "NC_000011.10", "description": "NC_000011.10:g.100del", **human}],
        "GRCH37": [{"chromosome_id": "NC_000011.9", "description": "NC_000011.9:g.100del", **human}],
    }
    assert error["details"].endswith("Options are given for Homo sapiens (human) only.")


@pytest.mark.parametrize("reference_id", ["KJ082064.1", "kj082064.1"])
def test_no_refseq_hint_for_a_genbank_only_sequence(reference_id):
    # KJ082064.1 has no RefSeq accession in the (synthetic) index.
    codes = [info["code"] for info in normalize(f"{reference_id}:g.100del").get("infos", [])]
    assert "IREFSEQAVAILABLE" not in codes


def test_gene_options_with_unknown_chromosomes(monkeypatch):
    # Suggestions on accessions outside the stored assemblies are all kept (not overwritten),
    # and the "only one organism" sentence needs every option to have that organism.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000017.11",
                "assemblies": ["GRCh38"],
                "transcripts": [{"id": "NM_007294.4"}],
            },
            {
                "id": "NT_000001.1",
                "assemblies": [],
                "transcripts": [{"id": "NM_007294.4"}],
            },
            {
                "id": "NT_000002.1",
                "assemblies": [],
                "transcripts": [{"id": "NM_007294.4"}],
            },
        ],
    )
    error = normalize("BRCA1:c.100del")["errors"][0]
    assert sum(len(options) for options in error["options"].values()) == 3
    assert "only" not in error["details"]


def test_gene_options_on_a_patch(monkeypatch):
    # A patch is grouped under its assembly, which comes with the gene references.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000017.11",
                "assemblies": ["GRCh38"],
                "transcripts": [{"id": "NM_182705.2"}],
            },
            {
                "id": "NW_017363817.1",
                "assemblies": ["GRCh38"],
                "transcripts": [{"id": "NM_182705.3"}],
            },
        ],
    )
    error = normalize("RFLNB:c.8G>A")["errors"][0]
    assert error["chr_ids"] == ["NC_000017.11", "NW_017363817.1"]
    assert [o["chromosome_id"] for o in error["options"]["GRCH38"]] == error["chr_ids"]
    assert error["details"].endswith("Options are given for Homo sapiens (human) only.")


def test_gene_options_partial_on_reference(monkeypatch):
    # A transcript partial on the reference is also suggested on its best non-partial reference.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000017.11",
                "assemblies": ["GRCh38"],
                "transcripts": [
                    {"id": "NM_182705.3", "type": "mRNA", "partial": True},
                    {"id": "NM_182705.2", "type": "mRNA", "partial": True},
                ],
            }
        ],
    )
    non_partial = {"id": "NW_017363817.1", "assemblies": ["GRCh38"]}
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references",
        lambda t: (
            [{"id": "NC_000017.11", "assemblies": ["GRCh38"], "partial": True}]
            + ([non_partial] if t == "NM_182705.3" else [])
        ),
    )
    options = normalize("RFLNB:c.8G>A")["errors"][0]["options"]["GRCH38"]
    assert [(o["transcript_id"], o["partial"]) for o in options] == [
        ("NM_182705.3", True),
        ("NM_182705.2", True),
    ]
    assert options[0]["non_partial_reference"] == non_partial
    assert options[0]["non_partial_description"] == "NW_017363817.1(NM_182705.3):c.8G>A"
    assert "non_partial_description" not in options[1]


def test_gene_options_still_annotated_first(monkeypatch):
    # NM_182705.2 is only in older releases on the chromosome: listed after NM_182705.3, with its last release.
    last_release = {"GRCh38": "20230315"}
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000017.11",
                "assemblies": ["GRCh38"],
                "transcripts": [
                    {"id": "NM_182705.2", "last_annotation_release": last_release},
                    {"id": "NM_182705.3"},
                ],
            }
        ],
    )
    options = normalize("RFLNB:c.8G>A")["errors"][0]["options"]["GRCH38"]
    assert [o["transcript_id"] for o in options] == ["NM_182705.3", "NM_182705.2"]
    assert "last_annotation_release" not in options[0]
    assert options[1]["last_annotation_release"] == last_release


def test_gene_options_where_still_annotated(monkeypatch):
    # On a sequence of both assemblies, NM_033032.3 is only annotated in GRCh37: listed there.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NW_003871091.1",
                "assemblies": ["GRCh38", "GRCh37"],
                "transcripts": [
                    {
                        "id": "NM_033032.3",
                        "type": "mRNA",
                        "last_annotation_release": {"GRCh38": None},
                    },
                    {
                        "id": "XM_017030240.1",
                        "type": "mRNA",
                        "last_annotation_release": {"GRCh37": None},
                    },
                    {
                        "id": "NM_033032.2",
                        "type": "mRNA",
                        "last_annotation_release": {
                            "GRCh38": None,
                            "GRCh37": "20190906",
                        },
                    },
                ],
            }
        ],
    )
    options = normalize("KRTAP2-2:c.10del")["errors"][0]["options"]
    assert {a: [o["transcript_id"] for o in o_s] for a, o_s in options.items()} == {
        "GRCH38": ["XM_017030240.1", "NM_033032.2"],
        "GRCH37": ["NM_033032.3"],
    }


def test_gene_options_separate_loci(monkeypatch):
    # CNTNAP3B has two loci on NC_000009.11: both transcripts suggested, the reference listed once.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000009.11",
                "assemblies": ["GRCh37"],
                "transcripts": [{"id": "NM_001201380.3", "type": "mRNA"}],
            },
            {
                "id": "NC_000009.11",
                "assemblies": ["GRCh37"],
                "transcripts": [{"id": "NM_001201380.2", "type": "mRNA"}],
            },
        ],
    )
    error = normalize("CNTNAP3B:c.10del")["errors"][0]
    assert [o["transcript_id"] for o in error["options"]["GRCH37"]] == [
        "NM_001201380.3",
        "NM_001201380.2",
    ]
    assert error["chr_ids"] == ["NC_000009.11"]


@pytest.mark.parametrize(
    "description, options, note",
    [
        ("RFLNB:c.8G>A", ["NC_000017.11(NM_182705.3):c.8G>A"], False),
        ("RFLNB:n.8G>A", ["NC_000017.11(NR_000001.1):n.8G>A"], False),
        (
            "RFLNB:r.8g>a",
            ["NC_000017.11(NM_182705.3):r.8g>a", "NC_000017.11(NR_000001.1):r.8g>a"],
            False,
        ),
        (
            "RFLNB:8G>A",
            ["NC_000017.11(NM_182705.3):c.8G>A", "NC_000017.11(NR_000001.1):n.8G>A"],
            False,
        ),
        (
            "RFLNB:g.8G>A",
            ["NC_000017.11(NM_182705.3):c.8G>A", "NC_000017.11(NR_000001.1):n.8G>A"],
            True,
        ),
    ],
)
def test_gene_options_coordinate_system(monkeypatch, description, options, note):
    # Only coding transcripts for c., non-coding ones for n., and their own for none or g.
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references",
        lambda gene: [
            {
                "id": "NC_000017.11",
                "assemblies": ["GRCh38"],
                "transcripts": [
                    {"id": "NM_182705.3", "type": "mRNA"},
                    {"id": "NR_000001.1", "type": "ncRNA"},
                    {"id": "id-RFLNB", "type": "exon"},
                ],
            }
        ],
    )
    error = normalize(description)["errors"][0]
    assert sorted(o["description"] for o in error["options"]["GRCH38"]) == options
    assert ("note" in error) == note


def test_gene_selector_options_coordinate_system():
    # NG_007485.1 has only coding CDKN2A transcripts: c. for n. and for g., with a note.
    for description, note in [
        ("NG_007485.1(CDKN2A):c.204_205insATC", None),
        (
            "NG_007485.1(CDKN2A):n.204_205insATC",
            "`CDKN2A` has no non-coding transcripts on `NG_007485.1`, so",
        ),
        (
            "NG_007485.1(CDKN2A):g.204_205insATC",
            "`CDKN2A` is a gene name. Its transcripts cannot",
        ),
    ]:
        error = normalize(description)["errors"][0]
        assert [o["description"] for o in error["options"]] == [
            "NG_007485.1(NM_058195.3):c.204_205insATC",
            "NG_007485.1(NM_000077.4):c.204_205insATC",
        ]
        assert (
            error.get("note") is None if note is None else error["note"].startswith(note)
        )
    options = normalize("NG_007485.1(CDKN2A):r.204_205insauc")["errors"][0]["options"]
    assert {o["description"].split(":")[1][:2] for o in options} == {"r."}
    # Of the inserted part only, not of the outer description.
    options = normalize("NG_012337.1:g.136delinsNG_007485.1(CDKN2A):g.200")["errors"][0][
        "options"
    ]
    assert [o["description"] for o in options] == [
        "NG_012337.1:g.136delinsNG_007485.1(NM_058195.3):c.200",
        "NG_012337.1:g.136delinsNG_007485.1(NM_000077.4):c.200",
    ]


def test_gene_selector_options_partial_on_reference(monkeypatch):
    # A transcript partial on the reference is also suggested on its best non-partial reference.
    monkeypatch.setattr(
        "mutalyzer.description.is_partial_selector", lambda f: f["id"] == "NM_000077.4"
    )
    non_partial = {"id": "NW_000001.1", "assemblies": ["GRCh38"]}
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references", lambda t: [non_partial]
    )
    monkeypatch.setattr(
        "mutalyzer.reference.get_annotation_releases",
        lambda r_id, assemblies, last_release=None: {a: "new" for a in assemblies},
    )
    monkeypatch.setattr(
        "mutalyzer.reference.get_annotation_assemblies",
        lambda r_id, assemblies, last_release=None: {a: f"{a}.p1" for a in assemblies},
    )
    options = normalize("NG_007485.1(CDKN2A):n.204_205insATC")["errors"][0]["options"]
    partial = [o for o in options if o.get("partial")]
    assert [o["transcript_id"] for o in partial] == ["NM_000077.4"]
    assert partial[0]["description"].startswith("NG_007485.1(NM_000077.4)")
    assert partial[0]["non_partial_description"].startswith("NW_000001.1(NM_000077.4)")
    assert partial[0]["non_partial_reference"] == {
        **non_partial,
        "annotation_releases": {"GRCh38": "new"},
        "annotation_assemblies": {"GRCh38": "GRCh38.p1"},
    }


def test_gene_selector_options_hgnc():
    # By the HGNC id of CDKN2A, as by its name.
    by_name = normalize("NG_007485.1(CDKN2A):c.100del")["errors"][0]
    by_hgnc = normalize("NG_007485.1(1787):c.100del")["errors"][0]
    assert by_hgnc["options"] == by_name["options"]


@pytest.mark.parametrize(
    "description, versions, annotation_of",
    [
        (
            "NG_007485.1(CDKN2A):c.100del",
            None,
            {"NM_058195.3": "NM_058195.3", "NM_000077.4": "NM_000077.4"},
        ),
        # Versions in different genes, as NM_053280.4 (ODF3) and NM_053280.5 (CIMAP1A).
        (
            "NG_012337.1(NM_003002):c.274G>T",
            ["NM_003002.2", "NM_012459.2"],
            {"NM_003002.2": "NM_003002.2", "NM_012459.2": "NM_012459.2"},
        ),
        # A protein by its transcript.
        (
            "NG_012337.1(NP_002993):p.Asp92Tyr",
            ["NP_002993.1", "NP_036591.2"],
            {"NP_002993.1": "NM_003002.2", "NP_036591.2": "NM_012459.2"},
        ),
    ],
)
def test_selector_options_transcript_annotation(
    monkeypatch, description, versions, annotation_of
):
    # Each option with the annotation history of its own transcript.
    if versions:
        monkeypatch.setattr(
            "mutalyzer.description.get_selector_versions", lambda selector_id, model: versions
        )
    monkeypatch.setattr(
        "mutalyzer.description.get_transcript_annotation",
        lambda reference_id, qualifiers: {"annotation_of": qualifiers.get("transcript")},
    )
    d = Description(description)
    d.retrieve_references()
    # The test models have no history: each transcript named in its qualifiers instead.
    annotations = d.references[description.split("(")[0]]["annotations"]
    for transcript_id in annotation_of.values():
        transcript, _ = get_selector_feature_model(annotations, transcript_id)
        transcript["qualifiers"] = {"transcript": transcript_id}
    d.pre_conversion_checks()
    options = d.errors[0]["options"]
    assert {o["transcript_id"]: o["annotation_of"] for o in options} == annotation_of


@pytest.mark.parametrize(
    "description, versions, details, options",
    [
        # As written, also n. for a coding transcript (no coordinate system choice).
        (
            "NG_012337.1(NM_003002):n.274G>T",
            ["NM_003002.2", "NM_012459.2"],
            "`NM_003002` is an invalid selector; it was identified as a `transcript"
            " accession without a version` selector.",
            ["NG_012337.1(NM_003002.2):n.274G>T", "NG_012337.1(NM_012459.2):n.274G>T"],
        ),
        (
            "NG_012337.1(NP_002993):p.Asp92Tyr",
            ["NP_002993.1", "NP_036591.2"],
            "`NP_002993` is an invalid selector; it was identified as a `protein"
            " accession without a version` selector.",
            ["NG_012337.1(NP_002993.1):p.Asp92Tyr", "NG_012337.1(NP_036591.2):p.Asp92Tyr"],
        ),
    ],
)
def test_selector_versions_options(monkeypatch, description, versions, details, options):
    # Two accessions of NG_012337.1 as if versions of one.
    monkeypatch.setattr(
        "mutalyzer.description.get_selector_versions", lambda selector_id, model: versions
    )
    error = normalize(description)["errors"][0]
    assert error["code"] == "ESELECTOROPTIONS"
    assert error["details"] == details
    assert [o["description"] for o in error["options"]] == options


def test_selector_versions_options_protein_partial(monkeypatch):
    # Partial by its transcript, with the non-partial references of that transcript.
    monkeypatch.setattr(
        "mutalyzer.description.get_selector_versions",
        lambda selector_id, model: ["NP_002993.1", "NP_036591.2"],
    )
    monkeypatch.setattr(
        "mutalyzer.description.is_partial_selector", lambda f: f["id"] == "NM_003002.2"
    )
    non_partial = {"id": "NW_000001.1", "assemblies": ["GRCh38"]}
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references",
        lambda t: [non_partial] if t == "NM_003002.2" else [],
    )
    options = normalize("NG_012337.1(NP_002993):p.Asp92Tyr")["errors"][0]["options"]
    assert options[0]["partial"]
    assert options[0]["non_partial_description"] == "NW_000001.1(NP_002993.1):p.Asp92Tyr"
    assert "partial" not in options[1]


def test_gene_selector_options_partial_on_inserted_reference(monkeypatch):
    # Also for a selector of an inserted part, replacing only its reference.
    monkeypatch.setattr(
        "mutalyzer.description.is_partial_selector", lambda f: f["id"] == "NM_000077.4"
    )
    non_partial = {"id": "NW_000001.1", "assemblies": ["GRCh38"]}
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references", lambda t: [non_partial]
    )
    options = normalize("NG_012337.1:g.136delinsNG_007485.1(CDKN2A):c.200")["errors"][0][
        "options"
    ]
    partial = [o for o in options if o.get("partial")]
    assert [(o["transcript_id"], o["reference_id"]) for o in partial] == [
        ("NM_000077.4", "NG_007485.1")
    ]
    assert (
        partial[0]["non_partial_description"]
        == "NG_012337.1:g.136delinsNW_000001.1(NM_000077.4):c.200"
    )


@pytest.mark.parametrize(
    "description, details",
    [
        (
            "GRCh37(NM_000015.2):c.10del",
            "`NM_000015.2` is not annotated in GRCh37."
            " It is annotated in T2T-CHM13v2 and GRCh38.",
        ),
        (
            "GRCh37(NM_999999.1):c.10del",
            "No reference could be found for `NM_999999.1` in GRCh37.",
        ),
        # On a sequence of both assemblies, only annotated in GRCh37: not GRCh38.
        (
            "T2T(NM_000016.1):c.10del",
            "`NM_000016.1` is not annotated in T2T. It is annotated in GRCh37.",
        ),
        # Annotated in the assembly named (by an alias), but not found: no claim.
        (
            "hg38(NM_000015.2):c.10del",
            "No reference could be found for `NM_000015.2` in hg38.",
        ),
        # The same for a gene, by its transcripts.
        (
            "T2T(GENEA):c.10del",
            "`GENEA` is not annotated in T2T. It is annotated in GRCh37.",
        ),
        (
            "GRCh38:g.100del",
            "`GRCh38` is an assembly, which needs a chromosome or a transcript to choose a"
            " reference sequence from it, e.g., `GRCh38(chr11)` or `GRCh38(NM_003002.4)`.",
        ),
    ],
)
def test_assembly_without_reference(monkeypatch, description, details):
    # Instead of "`GRCh37` could not be retrieved".
    monkeypatch.setattr(
        "mutalyzer.description.get_chromosome_from_selector", lambda a_id, s_id: None
    )
    references = {
        "NM_000015.2": [
            {"id": "NC_060932.1", "assemblies": ["T2T-CHM13v2"]},
            {"id": "NC_000008.11", "assemblies": ["GRCh38"]},
        ],
        "NM_000016.1": [
            {
                "id": "NW_1.1",
                "assemblies": ["GRCh37", "GRCh38"],
                "last_annotation_release": {"GRCh38": None},
            }
        ],
    }
    monkeypatch.setattr(
        "mutalyzer.description.get_transcript_references",
        lambda transcript_id: references.get(transcript_id, []),
    )
    genes = {
        "GENEA": [
            {
                "id": "NW_1.1",
                "assemblies": ["GRCh37", "GRCh38"],
                "transcripts": [
                    {"id": "NM_000016.1", "last_annotation_release": {"GRCh38": None}}
                ],
            }
        ]
    }
    monkeypatch.setattr(
        "mutalyzer.description.get_gene_references", lambda gene: genes.get(gene, [])
    )
    errors = normalize(description)["errors"]
    assert [(error["code"], error["details"]) for error in errors] == [
        ("ENOTINASSEMBLY", details)
    ]


def test_assembly_selector_partial_on_chromosome(monkeypatch):
    # Not the chromosome, since the transcript is partial there (e.g., a fix patch instead).
    monkeypatch.setattr(
        "mutalyzer.description.get_chromosome_from_selector", lambda a_id, s_id: "NG_012337.1"
    )
    references = [{"id": "NC_000011.10", "assemblies": ["GRCh38"], "partial": True}]
    monkeypatch.setattr("mutalyzer.description.get_transcript_references", lambda t: references)
    output = normalize("GRCh38(NM_003002.2):c.274G>T")
    assert output["normalized_description"] == "NG_012337.1(NM_003002.2):c.274G>T"
    assert output["infos"][1] == {
        "code": "IPARTIALCHROMOSOME",
        "details": "`NM_003002.2` is partial on the chromosome `NC_000011.10` in the NCBI annotation,"
        " so `NG_012337.1` is used.",
        "selector_id": "NM_003002.2",
        "chromosome_id": "NC_000011.10",
        "reference_id": "NG_012337.1",
    }
    references[0].pop("partial")
    codes = [i["code"] for i in normalize("GRCh38(NM_003002.2):c.274G>T")["infos"]]
    assert "IPARTIALCHROMOSOME" not in codes


def test_refseq_hint_from_the_named_assembly(monkeypatch, tmp_path):
    # L78833.1 points to different RefSeq accessions in two (synthetic) assemblies, so it is
    # ambiguous on its own: the hint comes from the assembly that was named, once.
    for assembly_id, refseq_id in (("GRCh38", "NG_012337.1"), ("GRCh37", "NG_000000.1")):
        index = {"assembly_id": assembly_id, "releases": {"1": "x"},
                 "sequences": {refseq_id: {"genbank": "L78833.1", "releases": ["1"]}}}
        (tmp_path / f"{assembly_id}.sequences.json").write_text(json.dumps(index))
    monkeypatch.setitem(settings, "MUTALYZER_ASSEMBLY_INDEX_DIR", str(tmp_path))
    _chromosome_ids.cache_clear()
    output = normalize("GRCh38(L78833.1):g.100del")
    assert output["normalized_description"] == "L78833.1:g.100del"
    assert [info["code"] for info in output["infos"]] == ["ASSEMBLY_CHROMOSOME_TO_ID", "IREFSEQAVAILABLE"]
    assert "NG_012337.1" in output["infos"][1]["details"]
    _chromosome_ids.cache_clear()
