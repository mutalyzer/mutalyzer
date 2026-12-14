import pytest

from mutalyzer.description import Description
from mutalyzer.reference import index_selector_features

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
