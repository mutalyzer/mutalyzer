import json

import pytest
from mutalyzer_retriever.configuration import settings
from mutalyzer_retriever.reference import _chromosome_ids

from mutalyzer.normalizer import normalize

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
    assert codes == [error["code"] for error in normalize(input_description)["errors"]]


@pytest.mark.parametrize("input_description, codes", get_tests(TESTS_ALL, "infos"))
def test_infos(input_description, codes):
    assert codes == [info["code"] for info in normalize(input_description)["infos"]]


@pytest.mark.parametrize(
    "description, sequence, normalized",
    [
        ("1A>T", "A", "1A>T"),
        ("1A>T", "AA", "1A>T"),
        ("2del", "AAAT", "3del"),
        ("[2del]", "AAAT", "3del"),
        ("[1del;2del]", "AAAT", "2_3del"),
        ("1_2insNG_012337.1:g.100", "AAAT", "1_2insT"),
        ("[9dup;14_15insCCTCT]", "CTCTCTCTCTCTCTTG", "10delinsCTCTCTC"),
        ("[1_2del;5_10inv]", "CACACCCCCA", "[3_4del;5_10inv]"),
        ("[2_7del;8_34inv;35_36del]", "GTTCGCGGGGAAAGGAAAAAAGCCGCCGGGCAGGAAA", "[2_7del;8_34inv;36_37del]"),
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
        "mutalyzer.description.get_gene_suggestions",
        lambda gene: {
            "NC_000017.11": [{"id": "NM_007294.4"}],
            "NT_000001.1": [{"id": "NM_007294.4"}],
            "NT_000002.1": [{"id": "NM_007294.4"}],
        },
    )
    error = normalize("BRCA1:c.100del")["errors"][0]
    assert sum(len(options) for options in error["options"].values()) == 3
    assert "only" not in error["details"]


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
