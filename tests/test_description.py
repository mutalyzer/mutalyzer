import pytest

from mutalyzer.description import Description, _select_by_coordinate_system
from mutalyzer.errors import partial_selector
from mutalyzer.infos import mrna_genomic_difference, partial_equivalent
from mutalyzer.normalizer import normalize
from mutalyzer.reference import get_selector_feature_model, index_selector_features

from .commons import monkey_patches

ASSEMBLY_TESTS = [
    (
        ["GRCh37", "hg19"],
        ["chr23", "23", "chrx", "x", "chrX", "X"],
        {"id": "NC_000023.10"},
    ),
    (
        ["GRCh37", "hg19"],
        ["chr24", "24", "chry", "y", "chrY", "Y"],
        {"id": "NC_000024.9"},
    ),
    (
        ["GRCh37", "hg19"],
        ["chr23", "23", "chrx", "x", "chrX", "X"],
        {"id": "NC_000023.10", "selector": {"id": "NM_004042.4"}},
        "NM_004042.4",
    ),
    (
        ["GRCh38", "hg38"],
        ["chr23", "23", "chrx", "x", "chrX", "X"],
        {"id": "NC_000023.11"},
    ),
    (
        ["GRCh38", "hg38"],
        ["chr24", "24", "chry", "y", "chrY", "Y"],
        {"id": "NC_000024.10"},
    ),
    (
        ["GRCh38", "hg38"],
        ["chr23", "23", "chrx", "x", "chrX", "X"],
        {"id": "NC_000023.11", "selector": {"id": "NM_004042.4"}},
        "NM_004042.4",
    ),
]


def get_tests():
    def _tests(assemblies, chromosomes, result, transcript=None):
        for assembly in assemblies:
            for chromosome in chromosomes:
                if transcript is None:
                    yield f"{assembly}({chromosome}):g.3250del", result
                else:
                    yield f"{assembly}({chromosome}({transcript})):g.3250del", result

    for t in ASSEMBLY_TESTS:
        yield from _tests(*t)


@pytest.mark.parametrize("description, reference_part", get_tests())
def test_assembly_chromosome_to_id(description, reference_part):
    d = Description(description)
    d.assembly_checks()
    assert d.corrected_model["reference"] == reference_part


@pytest.mark.parametrize(
    "position, current_selector, expected_ids",
    [(210, "", {"NR_SHARED"}), (500, "", set()), (210, "(NR_SHARED)", set())],
)
def test_equivalent_indexes_only_overlapping_ids(
    monkeypatch, position, current_selector, expected_ids
):
    def location(start, end):
        return {
            "type": "range",
            "start": {"type": "point", "position": start},
            "end": {"type": "point", "position": end},
            "strand": 1,
        }

    def gene(name, start, end):
        return {
            "id": name, "type": "gene", "location": location(start, end),
            "features": [{
                "id": "NR_SHARED", "type": "ncRNA", "location": location(start, end),
                "features": [{"type": "exon", "location": location(start, end)}],
            }],
        }

    reference = {
        "annotations": {
            "id": "REF", "type": "record", "location": location(0, 1000),
            "qualifiers": {"mol_type": "genomic DNA"},
            "features": [gene("A", 0, 50), gene("B", 200, 250)],
        },
        "sequence": {"seq": "A" * 1000},
    }
    requested = []

    def index(annotations, selector_ids=None):
        requested.append(selector_ids)
        return index_selector_features(annotations, selector_ids)

    monkeypatch.setattr("mutalyzer.description.index_selector_features", index)
    d = Description(f"REF{current_selector}:g.{position + 1}del")
    d.references = {"REF": reference, "reference": reference}
    d.construct_equivalent(other={
        "reference": {"id": "REF"}, "coordinate_system": "i",
        "variants": [{
            "type": "deletion", "source": "reference",
            "location": location(position, position + 1),
        }],
    })
    assert requested == [expected_ids]
    # Even though only B overlaps, lookup must retain the first copy in A.
    assert d.equivalent == (
        {"n": [{"description": "REF(NR_SHARED):n.50+161del"}]} if expected_ids else {}
    )


def _shared_selector_reference(first_partial, second_partial):
    """NR_SHARED in gene A (0-50) and gene B (200-250), each copy partial or not."""
    def location(start, end):
        return {
            "type": "range",
            "start": {"type": "point", "position": start},
            "end": {"type": "point", "position": end},
            "strand": 1,
        }

    def gene(name, start, end, partial):
        transcript = {
            "id": "NR_SHARED", "type": "ncRNA", "location": location(start, end),
            "features": [{"type": "exon", "location": location(start, end)}],
        }
        if partial:
            transcript["qualifiers"] = {"partial": True}
        return {"id": name, "type": "gene", "location": location(start, end),
                "features": [transcript]}

    return {
        "annotations": {
            "id": "REF", "type": "record", "location": location(0, 1000),
            "qualifiers": {"mol_type": "genomic DNA"},
            "features": [gene("A", 0, 50, first_partial), gene("B", 200, 250, second_partial)],
        },
        "sequence": {"seq": "A" * 1000},
    }, location(210, 211)


@pytest.mark.parametrize(
    "first_partial, second_partial, equivalent, infos",
    [
        # The conversion uses the first copy (A), so its partial counts, not B's.
        (True, False, {}, ["IPARTIALSELECTOR"]),
        (False, True, {"n": [{"description": "REF(NR_SHARED):n.50+161del"}]}, []),
    ],
)
def test_equivalent_partial_copy_used(first_partial, second_partial, equivalent, infos):
    reference, location = _shared_selector_reference(first_partial, second_partial)
    d = Description("REF:g.211del")
    d.references = {"REF": reference, "reference": reference}
    d.construct_equivalent(other={
        "reference": {"id": "REF"}, "coordinate_system": "i",
        "variants": [{"type": "deletion", "source": "reference", "location": location}],
    })
    assert d.equivalent == equivalent
    assert [i["code"] for i in d.infos] == infos


def test_equivalent_annotation_copy_used(monkeypatch):
    # The annotation of the copy the conversion uses (A), not of the overlapping one (B).
    reference, location = _shared_selector_reference(False, False)
    genes = reference["annotations"]["features"]
    for gene, copy in zip(genes, ("A", "B")):
        gene["features"][0]["qualifiers"] = {"copy": copy}
    monkeypatch.setattr(
        "mutalyzer.description.get_transcript_annotation",
        lambda reference_id, qualifiers: {"annotation_of": qualifiers.get("copy")},
    )
    d = Description("REF:g.211del")
    d.references = {"REF": reference, "reference": reference}
    d.construct_equivalent(other={
        "reference": {"id": "REF"}, "coordinate_system": "i",
        "variants": [{"type": "deletion", "source": "reference", "location": location}],
    })
    assert d.equivalent == {
        "n": [{"description": "REF(NR_SHARED):n.50+161del", "annotation_of": "A"}]
    }


@pytest.mark.parametrize(
    "description, options",
    [
        ("NG_012337.1(NM_018195.3):c.1del", ["NC_000011.10(NM_018195.3):c.1del"]),
        # By its transcript (the index has transcripts).
        ("NG_012337.1(NP_060665.3):p.Met1Val", ["NC_000011.10(NP_060665.3):p.Met1Val"]),
        # The partial selector is in the inserted part: no other main reference helps.
        ("NG_012337.1:g.5100delinsNG_012337.1(NM_018195.3):c.1_3", None),
    ],
)
def test_partial_selector_options_main_reference_only(monkeypatch, description, options):
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references",
        lambda transcript_id: (
            [{"id": "NC_000011.10", "assemblies": ["GRCh38"]}]
            if transcript_id == "NM_018195.3"
            else []
        ),
    )
    errors = normalize(description)["errors"]
    assert [e["code"] for e in errors] == ["EPARTIALSELECTOR"]
    assert errors[0].get("options") == options


def test_equivalent_annotation_releases(monkeypatch):
    # The NCBI annotation of each transcript on the reference, on c. and n. descriptions.
    annotation = {
        "assemblies": ["GRCh38"],
        "annotation_releases": {"GRCh38": "RS_2026_11"},
    }
    monkeypatch.setattr(
        "mutalyzer.description.get_transcript_annotation",
        lambda reference_id, qualifiers: (
            annotation if reference_id == "TEST_REF" else {}
        ),
    )
    equivalent = normalize("TEST_REF:g.150del")["equivalent_descriptions"]
    assert set(equivalent) == {"c", "n"}
    for entries in equivalent.values():
        for entry in entries:
            assert {key: entry[key] for key in annotation} == annotation


@pytest.mark.parametrize("reverse_genes", [False, True])
def test_equivalent_strand_per_selector(monkeypatch, reverse_genes):
    # A minus strand gene first (MINUS before PLUS) does not shift the PLUS descriptions.
    retrieve_references = Description.retrieve_references

    def retrieve_and_reorder(self):
        retrieve_references(self)
        if reverse_genes:
            self.references["TEST_REF"]["annotations"]["features"].reverse()

    monkeypatch.setattr(Description, "retrieve_references", retrieve_and_reorder)
    equivalent = normalize("TEST_REF:g.147_148del")["equivalent_descriptions"]
    assert sorted(e["description"] for e in equivalent["c"] + equivalent["n"]) == [
        "TEST_REF(NM_MINUS):c.*27_*28del",
        "TEST_REF(NM_PLUS):c.13_14del",
        "TEST_REF(NR_MINUS):n.905_906del",
        "TEST_REF(NR_PLUS):n.49_50del",
    ]


def test_equivalent_skips_mrna_without_cds():
    # NM_NOCDS (complete, no CDS) overlaps, but has no c. description.
    result = normalize("TEST_REF:g.1360del")
    assert result["normalized_description"] == "TEST_REF:g.1354_1362T[8]"
    assert "equivalent_descriptions" not in result


def test_partial_selector():
    references = [{"id": "NW_017363817.1", "assemblies": ["GRCh38"], "tag": "MANE Select"}]
    error = partial_selector(
        "NC_000017.11", "NM_182705.3", references,
        ["NW_017363817.1(NM_182705.3):c.8G>A"], ["reference", "selector", "id"],
    )
    assert error == {
        "code": "EPARTIALSELECTOR",
        "details": "`NM_182705.3` is partial on `NC_000017.11` in the NCBI annotation. It is not"
        " partial on NW_017363817.1 (GRCh38, MANE Select).",
        "selector_id": "NM_182705.3",
        "reference_id": "NC_000017.11",
        "non_partial_references": references,
        "options": ["NW_017363817.1(NM_182705.3):c.8G>A"],
        "paths": [["reference", "selector", "id"]],
    }
    assert "non_partial_references" not in partial_selector("NC_1.1", "NM_1.1")
    error = partial_selector("NC_1.1", "NM_1.1", None, None, None, "GRCh38", ["NC_1.1"])
    assert error["details"] == (
        "`NM_1.1` is partial on the only GRCh38 sequence it is annotated on (`NC_1.1`) in the"
        " NCBI annotation."
    )


def test_mrna_genomic_difference_references():
    references = [{"id": "NW_025791792.1", "assemblies": ["GRCh38"], "tag": "MANE Select"}]
    info = mrna_genomic_difference("NM_053005.5", "NC_000011.10", "Some differences", references)
    assert info["details"] == (
        "The NCBI annotation notes differences between the sequences of NM_053005.5 and"
        ' NC_000011.10: "Some differences". On NW_025791792.1 (GRCh38, MANE Select), its NCBI'
        " annotation includes no note about differences."
    )
    assert info["non_partial_references"] == references
    assert "non_partial_references" not in mrna_genomic_difference("NM_1.1", "NC_1.1")
    # Annotated nowhere without differences.
    references = [
        {"id": "NC_060935.1", "assemblies": ["T2T-CHM13v2"], "differences": (
            "The RefSeq transcript has 4 substitutions compared to this genomic sequence")},
        {"id": "NW_025791792.1", "assemblies": ["GRCh38"], "differences": "2 substitutions"},
    ]
    info = mrna_genomic_difference("NM_053005.5", "NC_000011.10", None, references)
    assert info["details"] == (
        "The NCBI annotation notes differences between the sequences of NM_053005.5 and"
        " NC_000011.10. NM_053005.5 is not partial, but has noted differences, on"
        " NC_060935.1 (T2T-CHM13v2: 4 substitutions), NW_025791792.1 (GRCh38: 2 substitutions)."
    )
    # Not the reference itself.
    info = mrna_genomic_difference("NM_053005.5", "NC_060935.1", None, references)
    assert info["non_partial_references"] == references[1:]
    assert "NC_060935.1 (" not in info["details"]
    assert "non_partial_references" not in mrna_genomic_difference("NM_1", "NC_1", None, [{"id": "NC_1"}])


def test_partial_equivalent_references():
    references = [{"id": "NW_017363817.1", "assemblies": ["GRCh38"], "tag": "MANE Select"}]
    info = partial_equivalent("NM_182705.3", "NC_000017.11", references)
    assert info["details"] == (
        "`NM_182705.3` is partial on `NC_000017.11` in the NCBI annotation, so no"
        " description with it is given. It is not partial on NW_017363817.1 (GRCh38, MANE Select)."
    )
    assert info["non_partial_references"] == references
    assert "non_partial_references" not in partial_equivalent("NM_1.1", "NC_1.1")


def test_check_selector_models_ribosomal_slippage_one_slice():
    # The chromosome models merge the CDS slices (e.g., OAZ3 on NC_000001.11): still an error.
    d = Description("NM_004152.3:c.10del")
    d.retrieve_references()
    transcript, _ = get_selector_feature_model(d.references["NM_004152.3"]["annotations"], "NM_004152.3")
    first, second = [f for f in transcript["features"] if f["type"] == "CDS"]
    first["location"]["end"] = second["location"]["end"]
    transcript["features"].remove(second)
    d.pre_conversion_checks()
    assert [error["code"] for error in d.errors] == ["ECDSSLICES"]


def test_check_selector_models_sequence_mismatch(monkeypatch):
    # Only models from the assemblies (cache API) carry sequence_mismatch.
    references = [{"id": "NW_1.1", "assemblies": ["GRCh38"]}]
    monkeypatch.setattr("mutalyzer.reference.get_transcript_references", lambda t: references)
    d = Description("TEST_REF(NM_PLUS):c.10del")
    d.retrieve_references()
    transcript, _ = get_selector_feature_model(d.references["TEST_REF"]["annotations"], "NM_PLUS")
    transcript["qualifiers"] = {"sequence_mismatch": True, "sequence_mismatch_details": "1 substitution"}
    d.pre_conversion_checks()
    assert d.errors == []
    assert d.infos == [mrna_genomic_difference("NM_PLUS", "TEST_REF", "1 substitution", references)]


@pytest.mark.parametrize(
    "coordinate_system, transcript_c_s, systems, note",
    [
        ("c", ["c", "n"], ["c", False], None),
        ("n", ["c", "n"], [False, "n"], None),
        ("r", ["c", "n"], ["r", "r"], None),
        ("p", ["c", "n"], ["p", False], None),
        (None, ["c", "n"], ["c", "n"], None),
        # A CDS (p) or an exon ("") is not suggested.
        ("c", ["c", "p", ""], ["c", False, False], None),
        # Unknown, e.g., with an older index: as given.
        ("g", [None], ["g"], None),
        (
            "g",
            ["c", "n"],
            ["c", "n"],
            "`G` is a gene name. Its transcripts cannot be described using the `g.`",
        ),
        (
            "m",
            ["c"],
            ["c"],
            "`G` is a gene name. Its transcripts cannot be described using the `m.`",
        ),
        (
            "c",
            ["n"],
            ["n"],
            "`G` has no coding transcripts, so the options use `n.` instead of `c.`",
        ),
        (
            "n",
            ["c", "p"],
            ["c", False],
            "`G` has no non-coding transcripts, so the options use `c.`",
        ),
        (
            "p",
            ["n"],
            [],
            "`G` has no coding transcripts, so there is no protein to describe.",
        ),
    ],
)
def test_select_by_coordinate_system(coordinate_system, transcript_c_s, systems, note):
    output = _select_by_coordinate_system(
        "G", coordinate_system, list(enumerate(transcript_c_s))
    )
    assert output[0] == [(i, c_s) for i, c_s in enumerate(systems) if c_s is not False]
    assert output[1] is None if note is None else output[1].startswith(note)
