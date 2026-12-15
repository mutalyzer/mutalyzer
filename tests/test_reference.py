import pytest
from mutalyzer_retriever.retriever import get_reference_model_segmented

from mutalyzer.reference import (
    get_internal_selector_model,
    get_non_partial_references,
    get_selector_feature,
    get_selector_feature_model,
    get_selector_versions,
    index_selector_features,
)

from .commons import monkey_patches


def test_get_reference_model_segmented_record_no_siblings_ancestors_no_descendants():
    feature_model = {
        "id": "NG_012337.1",
        "type": "record",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 0},
            "end": {"type": "point", "position": 15948},
        },
        "qualifiers": {
            "mol_type": "genomic DNA",
            "chromosome": "11",
            "dbxref": "taxon:9606",
            "map": "11q23",
            "name": "11",
            "genome": "genomic",
        },
    }
    assert feature_model == get_reference_model_segmented(
        "NG_012337.1", "NG_012337.1", False, True, False
    )


def test_get_reference_model_segmented_transcript_no_siblings_ancestors_descendants():
    feature_model = {
        "id": "NG_012337.1",
        "type": "record",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 0},
            "end": {"type": "point", "position": 15948},
        },
        "qualifiers": {
            "mol_type": "genomic DNA",
            "chromosome": "11",
            "dbxref": "taxon:9606",
            "map": "11q23",
            "name": "11",
            "genome": "genomic",
        },
        "features": [
            {
                "id": "C11orf57",
                "type": "gene",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 0},
                    "end": {"type": "point", "position": 3304},
                    "strand": 1,
                },
                "qualifiers": {"name": "C11orf57", "HGNC": "25569"},
                "features": [
                    {
                        "id": "NM_018195.3",
                        "type": "mRNA",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 135},
                            "end": {"type": "point", "position": 3304},
                            "strand": 1,
                        },
                        "qualifiers": {"partial": True},
                        "features": [
                            {
                                "id": "exon-NM_018195.3-1",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 135},
                                    "end": {"type": "point", "position": 189},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_018195.3-2",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 618},
                                    "end": {"type": "point", "position": 3304},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "NP_060665.3",
                                "type": "CDS",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 135},
                                    "end": {"type": "point", "position": 1126},
                                    "strand": 1,
                                },
                                "qualifiers": {
                                    "exception": "annotated by transcript or proteomic data",
                                    "partial": True,
                                },
                            },
                        ],
                    },
                ],
            },
        ],
    }
    assert feature_model == get_reference_model_segmented("NG_012337.1", "NM_018195.3")


def test_get_reference_model_segmented_transcript_no_siblings_ancestors_no_descendants():
    feature_model = {
        "id": "NG_012337.1",
        "type": "record",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 0},
            "end": {"type": "point", "position": 15948},
        },
        "qualifiers": {
            "mol_type": "genomic DNA",
            "chromosome": "11",
            "dbxref": "taxon:9606",
            "map": "11q23",
            "name": "11",
            "genome": "genomic",
        },
        "features": [
            {
                "id": "C11orf57",
                "type": "gene",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 0},
                    "end": {"type": "point", "position": 3304},
                    "strand": 1,
                },
                "qualifiers": {"name": "C11orf57", "HGNC": "25569"},
                "features": [
                    {
                        "id": "NM_018195.3",
                        "type": "mRNA",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 135},
                            "end": {"type": "point", "position": 3304},
                            "strand": 1,
                        },
                        "qualifiers": {"partial": True},
                    },
                ],
            },
        ],
    }
    assert feature_model == get_reference_model_segmented(
        "NG_012337.1", "NM_018195.3", False, True, False
    )


def test_get_reference_model_segmented_transcript_no_siblings_no_ancestors_descendants():
    feature_model = {
        "id": "NM_018195.3",
        "type": "mRNA",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 135},
            "end": {"type": "point", "position": 3304},
            "strand": 1,
        },
        "qualifiers": {"partial": True},
        "features": [
            {
                "id": "exon-NM_018195.3-1",
                "type": "exon",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 135},
                    "end": {"type": "point", "position": 189},
                    "strand": 1,
                },
            },
            {
                "id": "exon-NM_018195.3-2",
                "type": "exon",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 618},
                    "end": {"type": "point", "position": 3304},
                    "strand": 1,
                },
            },
            {
                "id": "NP_060665.3",
                "type": "CDS",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 135},
                    "end": {"type": "point", "position": 1126},
                    "strand": 1,
                },
                "qualifiers": {
                    "exception": "annotated by transcript or proteomic data",
                    "partial": True,
                },
            },
        ],
    }
    assert feature_model == get_reference_model_segmented(
        "NG_012337.1", "NM_018195.3", False, False, True
    )


def test_get_reference_model_segmented_transcript_no_siblings_no_descendants_no_ancestors():
    feature_model = {
        "id": "NM_018195.3",
        "type": "mRNA",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 135},
            "end": {"type": "point", "position": 3304},
            "strand": 1,
        },
        "qualifiers": {"partial": True},
    }
    assert feature_model == get_reference_model_segmented(
        "NG_012337.1", "NM_018195.3", False, False, False
    )


def test_get_reference_model_segmented_transcript_include_siblings():
    feature_model = {
        "id": "NG_012337.1",
        "type": "record",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 0},
            "end": {"type": "point", "position": 15948},
        },
        "qualifiers": {
            "mol_type": "genomic DNA",
            "chromosome": "11",
            "dbxref": "taxon:9606",
            "map": "11q23",
            "name": "11",
            "genome": "genomic",
        },
        "features": [
            {
                "id": "SDHD",
                "type": "gene",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5000},
                    "end": {"type": "point", "position": 13948},
                    "strand": 1,
                },
                "qualifiers": {
                    "name": "SDHD",
                    "synonym": ["CBT1", "PGL", "PGL1", "SDH4"],
                    "HGNC": "10683",
                },
                "features": [
                    {
                        "id": "NM_003002.2",
                        "type": "mRNA",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 5000},
                            "end": {"type": "point", "position": 13948},
                            "strand": 1,
                        },
                        "features": [
                            {
                                "id": "exon-NM_003002.2-1",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 5000},
                                    "end": {"type": "point", "position": 5113},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-2",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 6010},
                                    "end": {"type": "point", "position": 6127},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-3",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 7020},
                                    "end": {"type": "point", "position": 7165},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-4",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 12958},
                                    "end": {"type": "point", "position": 13948},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "NP_002993.1",
                                "type": "CDS",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 5061},
                                    "end": {"type": "point", "position": 13124},
                                    "strand": 1,
                                },
                            },
                        ],
                    },
                ],
            }
        ],
    }

    assert feature_model == get_reference_model_segmented(
        "NG_012337.1", "NM_003002.2", True
    )


def test_get_reference_model_segmented_gene_no_siblings():
    feature_model = {
        "id": "NG_012337.1",
        "type": "record",
        "location": {
            "type": "range",
            "start": {"type": "point", "position": 0},
            "end": {"type": "point", "position": 15948},
        },
        "qualifiers": {
            "mol_type": "genomic DNA",
            "chromosome": "11",
            "dbxref": "taxon:9606",
            "map": "11q23",
            "name": "11",
            "genome": "genomic",
        },
        "features": [
            {
                "id": "SDHD",
                "type": "gene",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5000},
                    "end": {"type": "point", "position": 13948},
                    "strand": 1,
                },
                "qualifiers": {
                    "name": "SDHD",
                    "synonym": ["CBT1", "PGL", "PGL1", "SDH4"],
                    "HGNC": "10683",
                },
                "features": [
                    {
                        "id": "NM_003002.2",
                        "type": "mRNA",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 5000},
                            "end": {"type": "point", "position": 13948},
                            "strand": 1,
                        },
                        "features": [
                            {
                                "id": "exon-NM_003002.2-1",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 5000},
                                    "end": {"type": "point", "position": 5113},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-2",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 6010},
                                    "end": {"type": "point", "position": 6127},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-3",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 7020},
                                    "end": {"type": "point", "position": 7165},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "exon-NM_003002.2-4",
                                "type": "exon",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 12958},
                                    "end": {"type": "point", "position": 13948},
                                    "strand": 1,
                                },
                            },
                            {
                                "id": "NP_002993.1",
                                "type": "CDS",
                                "location": {
                                    "type": "range",
                                    "start": {"type": "point", "position": 5061},
                                    "end": {"type": "point", "position": 13124},
                                    "strand": 1,
                                },
                            },
                        ],
                    },
                ],
            }
        ],
    }

    assert feature_model == get_reference_model_segmented("NG_012337.1", "SDHD", False)


@pytest.mark.parametrize(
    "reference_id, feature_id, feature_model",
    [
        (
            "NG_012337.1",
            "NM_003002.2",
            {
                "id": "NM_003002.2",
                "type": "mRNA",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5000},
                    "end": {"type": "point", "position": 13948},
                    "strand": 1,
                },
                "features": [
                    {
                        "id": "exon-NM_003002.2-1",
                        "type": "exon",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 5000},
                            "end": {"type": "point", "position": 5113},
                            "strand": 1,
                        },
                    },
                    {
                        "id": "exon-NM_003002.2-2",
                        "type": "exon",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 6010},
                            "end": {"type": "point", "position": 6127},
                            "strand": 1,
                        },
                    },
                    {
                        "id": "exon-NM_003002.2-3",
                        "type": "exon",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 7020},
                            "end": {"type": "point", "position": 7165},
                            "strand": 1,
                        },
                    },
                    {
                        "id": "exon-NM_003002.2-4",
                        "type": "exon",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 12958},
                            "end": {"type": "point", "position": 13948},
                            "strand": 1,
                        },
                    },
                    {
                        "id": "NP_002993.1",
                        "type": "CDS",
                        "location": {
                            "type": "range",
                            "start": {"type": "point", "position": 5061},
                            "end": {"type": "point", "position": 13124},
                            "strand": 1,
                        },
                    },
                ],
            },
        ),
        (
            "NG_012337.1",
            "NP_002993.1",
            {
                "id": "NP_002993.1",
                "type": "CDS",
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5061},
                    "end": {"type": "point", "position": 13124},
                    "strand": 1,
                },
            },
        ),
    ],
)
def test_get_feature(reference_id, feature_id, feature_model):
    reference_model = get_reference_model_segmented(reference_id)["annotations"]
    assert get_selector_feature(reference_model, feature_id) == feature_model


@pytest.mark.parametrize(
    "reference_id, feature_id, feature_model",
    [
        (
            "NG_012337.1",
            "NM_003002.2",
            {
                "id": "NM_003002.2",
                "cds_id": "NP_002993.1",
                "gene_id": "SDHD",
                "type": "mRNA",
                "inverted": False,
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5000},
                    "end": {"type": "point", "position": 13948},
                    "strand": 1,
                },
                "exon": [(5000, 5113), (6010, 6127), (7020, 7165), (12958, 13948)],
                "cds": [(5061, 13124)],
            },
        ),
        (
            "NG_012337.1",
            "NP_002993.1",
            {
                "id": "NP_002993.1",
                "mrna_id": "NM_003002.2",
                "gene_id": "SDHD",
                "type": "CDS",
                "inverted": False,
                "location": {
                    "type": "range",
                    "start": {"type": "point", "position": 5061},
                    "end": {"type": "point", "position": 13124},
                    "strand": 1,
                },
                "exon": [(5000, 5113), (6010, 6127), (7020, 7165), (12958, 13948)],
                "cds": [(5061, 13124)],
            },
        ),
    ],
)
def test_get_internal_selector_model(reference_id, feature_id, feature_model):
    reference_model = get_reference_model_segmented(reference_id)["annotations"]
    assert get_internal_selector_model(reference_model, feature_id) == feature_model


def _location(start, end):
    return {
        "type": "range",
        "start": {"type": "point", "position": start},
        "end": {"type": "point", "position": end},
        "strand": 1,
    }


@pytest.mark.parametrize(
    "tag, mane_tag",
    [
        (["gencode_basic", "Ensembl_canonical", "MANE_Select"], "MANE Select"),
        (["MANE_Plus_Clinical"], "MANE Plus Clinical"),
        (["MANE Select"], "MANE Select"),
        (["gencode_basic", "gencode_primary"], None),
        # A string from a chromosome model cached before tags became lists.
        ("MANE Select", "MANE Select"),
    ],
)
def test_get_internal_selector_model_mane_tag(tag, mane_tag):
    # Ensembl writes MANE_Select, NCBI MANE Select.
    mrna = {
        "id": "ENST00000000001.1",
        "type": "mRNA",
        "location": _location(0, 100),
        "qualifiers": {"tag": tag},
        "features": [
            {"id": "exon-1", "type": "exon", "location": _location(0, 100)},
            {"id": "ENSP00000000001.1", "type": "CDS", "location": _location(10, 90)},
        ],
    }
    gene = {"id": "GENE", "type": "gene", "location": _location(0, 100), "features": [mrna]}
    annotations = {"id": "REF", "type": "record", "location": _location(0, 100), "features": [gene]}
    assert get_internal_selector_model(annotations, "ENST00000000001.1").get("tag") == mane_tag


def test_index_selector_features_first_of_repeated_id():
    # NM_1 is in two genes: the index keeps the first, as the search does.
    def mrna(gene):
        exon = {"id": f"exon-{gene}", "type": "exon", "location": _location(0, 10)}
        return {"id": "NM_1", "type": "mRNA", "location": _location(0, 10), "features": [exon]}
    genes = [
        {"id": gene, "type": "gene", "location": _location(0, 10), "features": [mrna(gene)]}
        for gene in ("A", "B")
    ]
    annotations = {"id": "REF", "type": "record", "location": _location(0, 10), "features": genes}
    index = index_selector_features(annotations)
    assert set(index) == {"NM_1"}
    assert index["NM_1"] == get_selector_feature_model(annotations, "NM_1")
    assert index["NM_1"][1] == [0, 0]


@pytest.fixture
def selector_tree():
    # The root is excluded, even when it could itself be a selector. A non-selector
    # with a matching id must not hide a later selector or its descendants.
    return {
        "id": "ROOT", "type": "mRNA", "features": [
            {"id": "NM_1", "type": "exon"},
            {"type": "gene", "features": []},
            {"id": "GENE", "type": "gene", "features": [
                {"id": "NM_1", "type": "mRNA", "features": [
                    {"type": "exon"},
                    {"id": "NP_1", "type": "CDS"},
                    {"id": "NP_1", "type": "CDS"},
                ]},
                {"id": "NR_1", "type": "ncRNA", "features": []},
            ]},
            {"id": "FLAT", "type": "gene", "features": [
                {"type": "exon"},
                {"id": "NP_FLAT", "type": "CDS"},
            ]},
            {"features": [
                {},
                {"id": "NM_1", "type": "mRNA", "features": [
                    {"id": "NP_2", "type": "CDS"},
                ]},
            ]},
        ],
    }


SELECTOR_PATHS = {
    "NM_1": [2, 0],
    "NP_1": [2, 0, 1],
    "NR_1": [2, 1],
    "FLAT": [3],
    "NP_FLAT": [3, 1],
    "NP_2": [4, 1, 0],
}


@pytest.mark.parametrize("prefix", [None, [], [7, 3]])
@pytest.mark.parametrize("selector_id, expected_path", SELECTOR_PATHS.items())
def test_selector_lookup_paths(selector_tree, selector_id, expected_path, prefix):
    original_prefix = None if prefix is None else list(prefix)
    expected_feature = selector_tree
    for i in expected_path:
        expected_feature = expected_feature["features"][i]
    feature, path = get_selector_feature_model(selector_tree, selector_id, prefix)
    assert feature is expected_feature
    assert path == (prefix or []) + expected_path
    assert prefix == original_prefix


@pytest.mark.parametrize("selector_id", ["ROOT", "GENE", "missing", "", None])
def test_selector_lookup_missing(selector_tree, selector_id):
    assert get_selector_feature_model(selector_tree, selector_id) == (None, None)


def test_selector_index_paths(selector_tree):
    index = index_selector_features(selector_tree)
    assert {key: value[1] for key, value in index.items()} == SELECTOR_PATHS
    for selector_id, (feature, path) in index.items():
        found, found_path = get_selector_feature_model(selector_tree, selector_id)
        assert feature is found
        assert path == found_path


@pytest.mark.parametrize(
    "selector_ids",
    [
        set(),
        {"NM_1"},
        {"NP_1", "NR_1", "FLAT"},
        {"NM_1", "NP_2"},  # Still descend into a duplicate after finding its id.
        {"ROOT", "GENE", "missing", "", None},
        {"NM_1", "missing"},
        set(SELECTOR_PATHS),
    ],
)
def test_selector_index_subset(selector_tree, selector_ids):
    original_ids = set(selector_ids)
    index = index_selector_features(selector_tree, selector_ids)
    expected_ids = SELECTOR_PATHS.keys() & selector_ids
    assert set(index) == expected_ids
    for selector_id in expected_ids:
        feature, path = get_selector_feature_model(selector_tree, selector_id)
        assert index[selector_id][0] is feature
        assert index[selector_id][1] == path
    assert selector_ids == original_ids


def test_selector_index_subset_stops_when_complete():
    class UnvisitedFeature(dict):
        def get(self, *args):
            pytest.fail("Indexing should stop once all requested selectors are found")

    selector = {"id": "NM_1", "type": "mRNA", "features": [UnvisitedFeature()]}
    annotations = {"features": [selector, UnvisitedFeature()]}
    index = index_selector_features(annotations, ["NM_1", "NM_1"])
    assert index["NM_1"][0] is selector
    assert index["NM_1"][1] == [0]
    assert index_selector_features(UnvisitedFeature(), []) == {}


@pytest.mark.parametrize("annotations", [{}, {"features": []}])
def test_selector_lookup_empty(annotations):
    assert get_selector_feature_model(annotations, "missing") == (None, None)
    assert index_selector_features(annotations) == {}


def test_selector_lookup_deep_tree():
    selector = {"id": "NM_1", "type": "mRNA"}
    annotations = selector
    for _ in range(1500):
        annotations = {"features": [annotations]}
    feature, path = get_selector_feature_model(annotations, "NM_1")
    assert feature is selector
    assert path == [0] * 1500
    index = index_selector_features(annotations)
    assert index["NM_1"][0] is selector
    assert index["NM_1"][1] == path


def test_non_partial_references(monkeypatch):
    t2t = {"id": "NC_060935.1", "assemblies": ["T2T-CHM13v2"]}
    t2t_differences = {**t2t, "differences": "4 substitutions"}
    patch = {"id": "NW_025791792.1", "assemblies": ["GRCh38"], "differences": "2 substitutions"}
    mane = {"id": "NW_1.1", "assemblies": ["GRCh38"], "tag": "MANE Select"}
    exact = {"id": "NT_1.1", "assemblies": ["GRCh38"]}
    alt = {"id": "NT_2.1", "assemblies": ["GRCh38"], "partial": True}
    own = {"id": "NC_000011.10", "assemblies": ["GRCh38"], "partial": True}
    references = {"NM_1.1": [t2t, patch, exact, own, mane, alt], "NM_2.1": [t2t_differences, own, patch]}
    monkeypatch.setattr(
        "mutalyzer.reference.get_transcript_references", lambda t: references.get(t, [])
    )
    # Not the reference, not partial, only without differences if there are any; own
    # assembly first, then MANE, a chromosome.
    assert get_non_partial_references("NM_1.1", "NC_000011.10") == [mane, exact, t2t]
    assert get_non_partial_references("NM_2.1", "NC_000011.10") == [patch, t2t_differences]
    assert get_non_partial_references("NM_3.1", "NC_000011.10") == []


def test_get_selector_versions():
    # Each once (NM_1.2 is in two genes); a version only for an id without one.
    def mrna(transcript_id, protein_id):
        return {"id": transcript_id, "type": "mRNA", "features": [{"id": protein_id, "type": "CDS"}]}
    genes = [
        {"id": "A", "type": "gene", "features": [mrna("NM_1.2", "NP_1.1"), mrna("NM_1.3", "NP_1.2")]},
        {"id": "B", "type": "gene", "features": [mrna("NM_1.2", "NP_1.1"), mrna("NM_10.1", "NP_10.1")]},
    ]
    model = {"annotations": {"id": "REF", "type": "record", "features": genes}}
    assert get_selector_versions("NM_1", model) == ["NM_1.2", "NM_1.3"]
    assert get_selector_versions("NP_1", model) == ["NP_1.1", "NP_1.2"]
    assert get_selector_versions("NM_1.1", model) == []
    assert get_selector_versions("NM_1.2", model) == []
    assert get_selector_versions("A", model) == []
