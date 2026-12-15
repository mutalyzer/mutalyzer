import copy
import itertools

from algebra import LCSgraph
from Bio.Seq import Seq
from Bio.SeqUtils import seq1, seq3
from mutalyzer_backtranslate import BackTranslate
from mutalyzer_hgvs_parser import to_model
from mutalyzer_hgvs_parser.exceptions import (
    NestedDescriptions,
    UnexpectedCharacter,
    UnexpectedEnd,
)
from mutalyzer_mutator import mutate
from mutalyzer_retriever.reference import (
    ASSEMBLIES,
    ASSEMBLY_ORGANISMS,
    get_annotation_age,
    get_assembly_chromosome_accession,
    get_assembly_id,
    get_assembly_order,
    get_reference_mol_type,
    get_transcript_annotation,
    resolve_reference_id,
)
from mutalyzer_retriever.related import get_cds_to_mrna
from mutalyzer_retriever.request import Http400, RequestErrors
from mutalyzer_retriever.retriever import (
    ReferenceParseError,
    get_chromosome_from_selector,
    get_gene_references,
    get_overlap_models,
    get_transcript_references,
)

from . import errors, infos
from .algebra import (
    algebra_variant_to_delins,
    algebra_variant_to_name_model,
    algebra_variants,
    graph_to_dot,
    to_hgvs,
    to_hgvs_dict,
    to_spdi,
)
from .checker import (
    are_sorted,
    contains_insert_length,
    contains_uncertain,
    is_extension_or_frameshift_length,
    is_overlap,
    splice_sites,
)
from .converter.extras import convert_amino_acids, convert_selector_model, get_mane_tag
from .converter.to_delins import to_delins, variants_to_delins
from .converter.to_hgvs_coordinates import (
    crossmap_to_hgvs_setup,
    point_to_hgvs,
    to_hgvs_locations,
)
from .converter.to_internal_coordinates import (
    crossmap_to_internal_setup,
    get_coordinate_system,
    point_to_internal,
    to_internal_coordinates,
)
from .converter.to_internal_indexing import to_internal_indexing
from .converter.to_rna import to_rna_reference_model, to_rna_sequences, to_rna_variants
from .description_model import (
    get_locations_min_max,
    get_reference_id,
    get_selector_id,
    location_to_description,
    model_to_string,
    variant_to_description,
    yield_reference_ids,
    yield_reference_selector_ids,
    yield_reference_selector_ids_coordinate_system,
    yield_sub_model,
    yield_values,
)
from .protein import (
    get_protein_description,
    get_protein_sequence,
    has_recoding_translation_exception,
    in_frame_description,
)
from .reference import (
    coordinate_system_from_mol_type,
    coordinate_system_from_selector,
    get_coordinate_system_from_reference,
    get_coordinate_system_from_selector_id,
    get_first_selector_id,
    get_gene_by_hgnc,
    get_gene_selector_ids,
    get_gene_selectors,
    get_internal_selector_model,
    get_mane_tag_value,
    get_non_partial_references,
    get_only_selector_id,
    get_protein_selector_model,
    get_reference_id_from_model,
    get_selector_feature,
    get_selector_versions,
    get_selectors_ids,
    get_sequence_length,
    get_value_by_path,
    index_selector_features,
    is_feature_inverted,
    is_partial_selector,
    is_selector_in_reference,
    overlap_min_max,
    retrieve_reference,
    slice_to_selector,
    with_annotation_releases,
    yield_overlap_ids,
)
from .util import (
    check_errors,
    construct_sequence,
    get_end,
    get_inserted_sequence,
    get_location_length,
    get_start,
    get_submodel_by_path,
    is_dna,
    is_rna,
    point_in_insertion,
    reverse_complement,
    reverse_path,
    set_by_path,
    slice_sequence,
    sort_variants,
)


def _slices_differ(chr_id, s_id):
    return slice_to_selector(
        retrieve_reference(chr_id, s_id)[0], s_id, True
    ) != slice_to_selector(retrieve_reference(s_id, s_id)[0], s_id)


def _get_sequence_view(seq, l_l=15, l_r=15):
    s = 0
    e = len(seq)
    if e - s > l_l + l_r:
        return {"left": seq[s : s + l_l], "right": seq[e - l_l : e]}
    if 0 < e - s <= l_l + l_r:
        return {"sequence": seq[s:e]}


def _get_view_inside(s, e, sequences, variant, l_l=15, l_r=15):
    ref_seq = sequences["reference"]
    view = {"start": s, "end": e, "type": "variant"}
    del_seq = ref_seq[s:e]
    if del_seq:
        view["deleted"] = _get_sequence_view(del_seq)
    ins_seq = get_inserted_sequence(variant, sequences)
    if ins_seq:
        view["inserted"] = _get_sequence_view(ins_seq)
        view["inserted"]["length"] = len(ins_seq)
    return view


def _get_view_outside(s, e, ref_seq):
    view = {"start": s, "end": e, "type": "outside"}
    seq = ref_seq[s:e]
    if seq:
        view.update(_get_sequence_view(seq))
    return view


def _get_segments(variants, ref_seq):
    points = []
    for variant in variants:
        points += [get_start(variant), get_end(variant)]
    points = [0] + points + [len(ref_seq)]
    return [(points[i - 1], points[i]) for i in range(len(points))[1:]]


def _invert_left_right(view, inv_view):
    inv_view["left"] = reverse_complement(view["right"])
    inv_view["right"] = reverse_complement(view["left"])


def _invert_view(v, inv_v):
    if inv_v.get("left") and inv_v.get("right"):
        _invert_left_right(v, inv_v)
    elif inv_v.get("sequence"):
        inv_v["sequence"] = reverse_complement(v["sequence"])


def _invert_views(views, ref_length):
    inv_vs = []
    for v in views[::-1]:
        inv_v = copy.deepcopy(v)
        inv_v["start"] = ref_length - v["end"]
        inv_v["end"] = ref_length - v["start"]
        if inv_v.get("type") == "outside":
            _invert_view(v, inv_v)
        if inv_v.get("type") == "variant":
            if inv_v.get("deleted"):
                _invert_view(v["deleted"], inv_v["deleted"])
            if inv_v.get("inserted"):
                _invert_view(v["inserted"], inv_v["inserted"])
        inv_vs.append(inv_v)
    return inv_vs


def view_delins(
    delins_variants, name_variants, sequences, left=15, right=15, invert=False
):
    ref_seq = sequences["reference"]
    segments = _get_segments(delins_variants, ref_seq)

    views = []
    for i, segment in enumerate(segments):
        if i % 2 == 0:
            view = _get_view_outside(*segment, ref_seq)
        else:
            view = {"description": variant_to_description(name_variants[i // 2])}
            view.update(
                _get_view_inside(
                    *segment, sequences, delins_variants[i // 2], left, right
                )
            )
        views.append(view)

    output = {"seq_length": len(ref_seq)}
    if invert:
        views = _invert_views(views, len(ref_seq))
        output["inverted"] = True
    output["views"] = views

    return output


def view_algebra_variants(variants, ref_seq, names=None):
    if names is None:
        names = [algebra_variant_to_name_model(v) for v in variants]
    return view_delins(
        [algebra_variant_to_delins(v) for v in variants],
        names,
        {"reference": ref_seq},
    )


def _select_by_coordinate_system(
    gene_name, coordinate_system, options, reference_id=None
):
    """
    The options of a gene to suggest for the coordinate system of the description, each
    with the coordinate system to use, and a note if that is not the given one.

    The options are [(option, the coordinate system of its transcript)]: c or n, "" for
    another type (e.g., a CDS), or None if unknown (e.g., with an older index). Per given
    coordinate system:

    - c.: the coding transcripts, else the non-coding ones with n. (note);
    - n.: the non-coding transcripts, else the coding ones with c. (note);
    - p.: the coding transcripts (if none, a note);
    - r.: both;
    - none: each its own c. or n.;
    - another one (g., m.): each its own c. or n. (note).

    An unknown one is kept, with the given coordinate system. With reference_id, the
    options are the transcripts on that reference only (the notes say so).
    """
    def coordinate_system_for(transcript_c_s):
        # False: not suggested.
        if transcript_c_s is None:
            return coordinate_system
        if transcript_c_s not in ("c", "n"):
            return False
        if coordinate_system in ("c", "n"):
            return transcript_c_s if transcript_c_s == coordinate_system else False
        if coordinate_system == "p":
            return "p" if transcript_c_s == "c" else False
        if coordinate_system == "r":
            return "r"
        return transcript_c_s

    selected = []
    for option, transcript_c_s in options:
        c_s = coordinate_system_for(transcript_c_s)
        if c_s is not False:
            selected.append((option, c_s))
    if selected:
        if coordinate_system not in (None, "c", "n", "r", "p") and any(
            c_s in ("c", "n") for _, c_s in selected
        ):
            return selected, errors.gene_coordinate_system_note(
                gene_name, coordinate_system
            )
        return selected, None
    if coordinate_system in ("c", "n"):
        fallback = [(option, c_s) for option, c_s in options if c_s in ("c", "n")]
        if fallback:
            return fallback, errors.gene_other_transcripts_note(
                gene_name, coordinate_system, reference_id
            )
    if coordinate_system == "p" and any(c_s == "n" for _, c_s in options):
        return selected, errors.gene_no_coding_transcripts_note(gene_name, reference_id)
    return selected, None


def _gene_transcript_options(references):
    """
    The transcripts of the gene references as options for _select_by_coordinate_system:
    [((reference index, transcript), its coordinate system)], None if the index has no
    type.
    """
    options = []
    for i, reference in enumerate(references):
        for transcript in reference["transcripts"]:
            if "type" in transcript:
                c_s = coordinate_system_from_selector(transcript) or ""
            else:
                c_s = None
            options.append(((i, transcript), c_s))
    return options


def _assembly_group(reference, entry):
    """
    The newest assembly where the transcript of entry is still annotated on the reference
    (e.g., GRCh37 for NM_033032.3 on NW_003871091.1), else the newest of the reference.
    """
    last_release = entry.get("last_annotation_release", {})
    assemblies = [get_assembly_id(assembly) for assembly in reference["assemblies"]]
    current = [
        get_assembly_id(assembly)
        for assembly in reference["assemblies"]
        if assembly not in last_release
    ]
    # The newest one where still annotated, else the newest one.
    for candidates in (current, assemblies):
        for assembly_id in ASSEMBLIES:
            if assembly_id in candidates:
                return assembly_id
    return None


def _get_selector_assemblies(selector_id):
    """
    The assemblies where a transcript or a gene is annotated, oldest last, as in the
    references indices: not those where only its sequence is (e.g., {"GRCh37": None}).
    """
    references = get_transcript_references(selector_id)
    if references:
        # A transcript: its last annotation releases per reference.
        annotated = [
            (reference["assemblies"], reference.get("last_annotation_release") or {})
            for reference in references
        ]
    else:
        # A gene: those of its transcripts, one of them annotated is enough.
        annotated = [
            (reference["assemblies"], transcript.get("last_annotation_release") or {})
            for reference in get_gene_references(selector_id)
            for transcript in reference["transcripts"]
        ]
    assemblies = set()
    for reference_assemblies, last_release in annotated:
        for assembly in reference_assemblies:
            # Absent: still annotated; None: never annotated there.
            if assembly not in last_release or last_release[assembly] is not None:
                assemblies.add(assembly)
    return sorted(assemblies, key=get_assembly_order)


class Description:
    def __init__(
        self,
        description=None,
        description_model=None,
        only_variants=False,
        sequence=None,
        stop_on_error=False,
    ):

        self.stop_on_errors = stop_on_error

        self.errors = []
        self.infos = []
        self.input_description = description if description else None
        self.input_model = description_model if description_model else {}
        self.only_variants = only_variants
        self.sequence = sequence
        self._check_input()

        self.corrected_model = copy.deepcopy(self.input_model)
        self.internal_coordinates_model = {}
        self.internal_indexing_model = {}
        self.delins_model = {}
        self.de_model = {}
        self.de_hgvs_internal_indexing_model = {}
        self.de_hgvs_internal_indexing_model_reverse = {}
        self.de_hgvs_coordinate_model = {}
        self.de_hgvs_model = {}
        self.de_hgvs_model_reverse = {}
        self.graph = None
        self.normalized_description = None
        self.chromosomal_descriptions = None
        self.protein = None
        self.rna = None

        self.references = {}
        # The paths of the assembly names reported by assembly_checks (no reference).
        self.not_in_assembly_paths = set()

        self.equivalent = {}
        self.back_translated_descriptions = []

    def _check_input(self):
        if self.input_description and not self.input_model:
            self._convert_description_to_model()
        elif self.input_description is None and self.input_model:
            # TODO: check the input_model
            self.input_description = model_to_string(self.input_model)
        elif self.input_description and self.input_model:
            # TODO: check the input_model
            model_description = model_to_string(self.input_model)
            if self.input_description != model_description:
                errors.mismatch(model_description, self.input_description)

    def _add_error(self, error):
        self.errors.append(error)

    def add_info(self, info):
        self.infos.append(info)

    def get_selector_id(self):
        if not self.corrected_model:
            return None
        return get_selector_id(self.corrected_model)

    def get_selector_model(self):
        selector_id = self.get_selector_id()
        if self.references and selector_id and self.references.get("reference"):
            return get_internal_selector_model(
                self.references["reference"]["annotations"], selector_id, True
            )
        return None

    def is_selector_model_valid(self):
        selector_model = self.get_selector_model()
        if not selector_model:
            return False
        if selector_model.get("type") in ("mRNA", "gene"):
            return bool(selector_model.get("cds"))
        return coordinate_system_from_mol_type(selector_model.get("type")) == "n"

    def is_inverted(self):
        selector_model = self.get_selector_model()
        return selector_model and selector_model.get("location") and selector_model["location"].get("strand") == -1

    @check_errors
    def _convert_description_to_model(self):
        start_rule = "variants" if self.only_variants else "description"
        try:
            model = to_model(self.input_description, start_rule)
        except UnexpectedCharacter as e:
            self._add_error(errors.syntax_uc(e))
        except UnexpectedEnd as e:
            self._add_error(errors.syntax_ueof(e))
        except NestedDescriptions as e:
            self._add_error(errors.syntax_nested(e))
        else:
            if start_rule == "variants":
                self.input_model = {"variants": model}
            else:
                self.input_model = model

    def _set_main_reference(self):
        reference_id = get_reference_id(self.corrected_model)
        if reference_id in self.references:
            self.references["reference"] = self.references[reference_id]
            self.sequence = self.references["reference"]["sequence"]["seq"]

    def _correct_reference_id(self, path, original_id, corrected_id):
        set_by_path(self.corrected_model, path, corrected_id)
        self.add_info(infos.corrected_reference_id(original_id, corrected_id, path))

    def _correct_lrg_reference_id(self, original_id, model, path):
        set_by_path(self.corrected_model, path[:-1], model)
        self.add_info(infos.corrected_lrg_reference(original_id, model, path))

    @staticmethod
    def _check_if_lrg_reference(reference_id):
        if not reference_id.startswith("LRG_"):
            return None

        for index, char in enumerate(reference_id):
            if char in {"t", "p"} and reference_id[index + 1:].isdigit():
                return {
                    "id": reference_id[:index],
                    "selector": {"id": reference_id[index:]}
                }

        return {"id": reference_id, "selector": None}

    def retrieve_references(self):
        """
        Populate the references from the corrected model.
        """
        if not self.corrected_model:
            return

        if self.only_variants and self.sequence:
            self.references["reference"] = {"sequence": {"seq": self.sequence}}

        for reference_id, path in yield_reference_ids(self.corrected_model):
            self._process_reference(reference_id, path)

    def _process_reference(self, reference_id, path):
        """
        Process a single reference: normalize if needed, then retrieve.
        """
        # Reported by assembly_checks (e.g., GRCh37(NM_000015.2)): not retrieved.
        if path in self.not_in_assembly_paths:
            return

        # Skip main reference if we already have it (only_variants with sequence)
        if self.only_variants and self.sequence and self._is_main_reference_path(path):
            return

        if self._handle_sequence_name(reference_id, path):
            return

        if self._handle_gene(reference_id, path):
            return

        if self._handle_lrg(reference_id, path):
            return

        self._retrieve_and_store_reference(reference_id, path)

    def _handle_sequence_name(self, reference_id, path):
        """
        Check if reference_id names an assembly sequence instead of being a RefSeq accession
        (checked before retrieving: a bare number would otherwise be fetched as an NCBI GI number,
        e.g., 7 is X51700.1, a cow mRNA):
        - a chromosome name given without its assembly (chr7, 7): an error with its chromosome
          in each assembly;
        - a UCSC or GRC name (chr1_KQ031383v1_fix): corrected to the accession;
        - a GenBank accession whose sequence also has a RefSeq accession (KQ031383.1, also
          NW_012132914.1): kept, with a hint about the RefSeq accession.
        Returns True if handled, False otherwise.
        """
        resolved = resolve_reference_id(reference_id)
        if not resolved:
            return False

        if resolved["reference_type"] == "chromosome":
            options = {}
            for assembly_id, option in resolved["options"].items():
                modified_model = copy.deepcopy(self.corrected_model)
                set_by_path(modified_model, path, option["chromosome_id"])
                options[assembly_id] = [{**option, "description": model_to_string(modified_model)}]
            self._add_error(errors.chromosome_as_reference_id(reference_id, options, path))
        elif resolved["reference_type"] == "genbank":
            accession = resolved["accession"]
            if accession == reference_id and "refseq" not in resolved:
                return False  # no RefSeq accession for this GenBank sequence: as any other id
            if accession != reference_id:  # e.g., in lower case: as in the index
                set_by_path(self.corrected_model, path, accession)
                self.add_info(infos.corrected_reference_id(reference_id, accession, path))
            self._retrieve_and_store_reference(accession, path)
            if "refseq" in resolved:
                hint = infos.refseq_available(accession, resolved["refseq"], path)
                if hint not in self.infos:  # already given if the assembly was named
                    self.add_info(hint)
        else:
            set_by_path(self.corrected_model, path, resolved["accession"])
            self.add_info(infos.sequence_name_to_id(reference_id, resolved["accession"], path))
            self._retrieve_and_store_reference(resolved["accession"], path)
        return True

    def _handle_gene(self, reference_id, path):
        """
        Check if reference_id is a gene name and handle it.
        Returns True if it was a gene (whether successful or error), False otherwise.
        """
        references = get_gene_references(reference_id)
        if not references:
            return False

        # By the coordinate system (e.g., only coding transcripts for c.), for the whole gene.
        # Of the description (part) with the gene, e.g., an inserted one.
        coordinate_system = get_submodel_by_path(self.corrected_model, path[:-2]).get("coordinate_system")
        selected, note = _select_by_coordinate_system(
            reference_id, coordinate_system, _gene_transcript_options(references)
        )
        # Per reference (not by id: a gene can have separate loci on one, e.g., CNTNAP3B on NC_000009.11).
        by_reference = {}
        for (i, transcript), c_s in selected:
            by_reference.setdefault(i, []).append((transcript, c_s))

        descriptions = {}
        for i, options in by_reference.items():
            reference = references[i]
            assemblies = reference["assemblies"]

            def annotation_age(option):
                transcript, _ = option
                return get_annotation_age({**transcript, "assemblies": assemblies})

            # Still annotated first (e.g., NM_182705.3 before NM_182705.2).
            transcripts = []
            for transcript, c_s in sorted(options, key=annotation_age):
                last_release = transcript.get("last_annotation_release")
                transcript = with_annotation_releases(transcript, reference["id"], assemblies, last_release)
                transcripts.append((transcript, c_s))
            suggestions = self._generate_gene_transcript_suggestions(
                self.corrected_model, reference["id"], transcripts, path
            )
            for entry in suggestions:
                group = _assembly_group(reference, entry)
                entry.update(ASSEMBLY_ORGANISMS.get(group, {}))
                descriptions.setdefault(group, []).append(entry)
        chr_ids = list(dict.fromkeys(reference["id"] for reference in references))
        self._add_error(errors.gene_as_reference_id(reference_id, chr_ids, descriptions, path, note))

        return True

    def _handle_lrg(self, reference_id, path):
        """
        Check if reference_id is LRG shorthand and handle it.
        Returns True if it was LRG shorthand, False otherwise.
        """
        lrg_parts = self._check_if_lrg_reference(reference_id)
        if not lrg_parts:
            return False

        if lrg_parts.get("selector"):
            # It's like LRG_Xty, correct and retrieve it
            set_by_path(self.corrected_model, path[:-1], lrg_parts)
            self.add_info(infos.corrected_lrg_reference(reference_id, lrg_parts, path))
            new_path = path[:-1] + ("id",)
            self._retrieve_and_store_reference(lrg_parts["id"], new_path)
            return True

        # It's just LRG_X, retrieve as is
        self._retrieve_and_store_reference(reference_id, path)
        return True

    def _is_main_reference_path(self, path):
        """
        Check if path points to the main reference (not a nested insertion/deletion reference).
        """
        return 'inserted' not in path and 'deleted' not in path

    def _generate_gene_transcript_suggestions(self, model, chr_id, transcript_options, path):
        """
        Generate suggested descriptions for each transcript option of a gene, with the
        coordinate system to use (transcript_options: [(transcript, coordinate system)]).
        """
        suggestions = []

        for transcript, coordinate_system in transcript_options:
            transcript_id = transcript.get("id")
            if not transcript_id:
                continue

            modified_model = copy.deepcopy(model)
            set_by_path(modified_model, path[:-1], {"id": chr_id, "selector": {"id": transcript_id}})
            if coordinate_system:
                get_submodel_by_path(modified_model, path[:-2])["coordinate_system"] = coordinate_system

            entry = {
                "description": model_to_string(modified_model),
                "transcript_id": transcript_id,
                "chromosome_id": chr_id,
            }

            if transcript.get("tag"):
                entry["tag"] = transcript["tag"]
            for key in ("last_annotation_release", "annotation_releases", "annotation_assemblies"):
                if transcript.get(key):
                    entry[key] = transcript[key]
            # Partial on the reference (e.g., NM_182705.3 on chr17): also on its best non-partial one.
            if transcript.get("partial"):
                entry["partial"] = True
                non_partial = get_non_partial_references(transcript_id, chr_id)
                if non_partial:
                    set_by_path(modified_model, path[:-1], {"id": non_partial[0]["id"], "selector": {"id": transcript_id}})
                    entry["non_partial_reference"] = non_partial[0]
                    entry["non_partial_description"] = model_to_string(modified_model)

            suggestions.append(entry)

        return suggestions

    def _retrieve_and_store_reference(self, reference_id, path):
        """
        Retrieve a single reference by ID and store it.
        """
        selector_id = get_selector_id(get_submodel_by_path(self.corrected_model, path[:-2]))
        reference_model, error = retrieve_reference(reference_id, selector_id)

        if not reference_model:
            if isinstance(error, ReferenceParseError):
                self._add_error(errors.reference_not_parsed(reference_id, path))
            else:
                self._add_error(errors.reference_not_retrieved(reference_id, path))
            return

        # Check if a different reference_id was retrieved (e.g., version correction)
        actual_ref_id = get_reference_id_from_model(reference_model)
        if actual_ref_id != reference_id:
            self._correct_reference_id(path, reference_id, actual_ref_id)
            reference_id = actual_ref_id

        self._add_to_references(reference_id, reference_model)

        if reference_id.startswith("LRG_"):
            self.add_info(infos.lrg_warning(reference_id, path))

        self._set_main_reference()

    def _add_to_references(self, ref_id, reference_model):
        """
        Add or update reference in self.references, merging features if it exists.
        """
        if ref_id not in self.references:
            self.references[ref_id] = reference_model
            return

        existing_annotations = self.references[ref_id]["annotations"]
        new_annotations = reference_model["annotations"]
        if existing_annotations != new_annotations:
            self._merge_annotations(existing_annotations, new_annotations)

    def _merge_annotations(self, existing_annotations, new_annotations):
        """
        Merge features from new_annotations into existing_annotations without duplicates.
        """
        existing_features = existing_annotations.get("features")
        new_features = new_annotations.get("features")

        if not new_features:
            return

        if not existing_features:
            existing_annotations["features"] = new_features
            return

        existing_ids = {f.get("id") for f in existing_features if f.get("id")}

        for feature in new_features:
            feature_id = feature.get("id")
            if not feature_id or feature_id not in existing_ids:
                existing_features.append(feature)

    @check_errors
    def _check_selectors_in_references(self):
        for reference_id, selector_id, path in yield_reference_selector_ids(
            self.corrected_model
        ):
            if not is_selector_in_reference(selector_id, self.references[reference_id]):
                self.handle_selector_not_found(reference_id, selector_id, path)

    def _correct_selector_id(self, path, original_id, corrected_id, correction_source):
        set_by_path(self.corrected_model, path, corrected_id)
        self.add_info(
            infos.corrected_selector_id(
                original_id, corrected_id, correction_source, path
            )
        )

    def _generate_selector_suggestions(
        self, reference_id, model, transcript_options, path, gene_name=None,
        by_coordinate_system=True,
    ):
        # Each feature looked up once, in one pass over the model (e.g., a chromosome).
        annotations = self.references[reference_id]["annotations"]
        found = index_selector_features(annotations, transcript_options)
        features = {}
        for transcript_id in transcript_options:
            if transcript_id in found:
                features[transcript_id] = found[transcript_id][0]
            else:
                features[transcript_id] = get_selector_feature(annotations, transcript_id)
        # A protein by its transcript (e.g., NP_003632.3 by NM_003641.4): the annotation
        # history and the non-partial references are of the transcript.
        transcripts = dict(features)
        for transcript_id, (feature, feature_path) in found.items():
            if feature["type"] == "CDS" and len(feature_path) > 1:
                transcripts[transcript_id] = get_value_by_path(annotations, feature_path[:-1])
        if by_coordinate_system:
            # By the coordinate system (e.g., only coding transcripts for c.).
            options = [
                (transcript_id, coordinate_system_from_selector(features[transcript_id]) or "")
                for transcript_id in transcript_options
            ]
            # Of the description (part) with the selector, e.g., an inserted one.
            coordinate_system = get_submodel_by_path(model, path[:-3]).get("coordinate_system")
            selected, note = _select_by_coordinate_system(
                gene_name, coordinate_system, options, reference_id
            )
        else:
            # Versions of one accession: the description as it is.
            selected, note = [(transcript_id, None) for transcript_id in transcript_options], None
        suggestions = []
        for transcript_id, coordinate_system in selected:
            modified_model = copy.deepcopy(model)
            set_by_path(modified_model, path, transcript_id)
            if coordinate_system:
                get_submodel_by_path(modified_model, path[:-3])["coordinate_system"] = coordinate_system
            entry = {
                "description": model_to_string(modified_model),
                "transcript_id": transcript_id,
                "reference_id": reference_id,
            }
            transcript = transcripts[transcript_id]
            # Its NCBI annotation releases on an assembly sequence (e.g., NM_003002.3 only
            # until 2018), as for the equivalent descriptions.
            entry.update(
                get_transcript_annotation(reference_id, (transcript or {}).get("qualifiers") or {})
            )
            # Partial on the reference (e.g., NM_182705.3 on chr17): also on its best non-partial one.
            if transcript and is_partial_selector(transcript):
                entry["partial"] = True
                non_partial = get_non_partial_references(transcript["id"], reference_id)
                if non_partial:
                    # The reference of the selector, e.g., of an inserted part.
                    set_by_path(modified_model, path[:-2] + ("id",), non_partial[0]["id"])
                    entry["non_partial_reference"] = non_partial[0]
                    entry["non_partial_description"] = model_to_string(modified_model)
            suggestions.append(entry)
        return suggestions, note


    def handle_selector_not_found(self, reference_id, selector_id, path):
        """
        Checks if the `selector_id` is either an accession without a version
        (e.g., `NM_003002`), a gene name, HGNC gene id, or uses the legacy
        format (e.g., `SDHD_v1`) and updates the description model
        correspondingly, based on the provided tree path.

        :param reference_id: The reference id.
        :param selector_id: The selector id.
        :param path: Path in the description model tree.
        """
        # An accession without a version, e.g., NM_003002: its versions on the reference.
        versions = get_selector_versions(selector_id, self.references[reference_id])
        if len(versions) == 1:
            self._correct_selector_id(path, selector_id, versions[0], "the annotations")
            return
        if len(versions) > 1:
            options, _ = self._generate_selector_suggestions(
                reference_id, self.corrected_model, versions, path, by_coordinate_system=False
            )
            feature = get_selector_feature(self.references[reference_id]["annotations"], versions[0])
            accession_type = "protein" if feature["type"] == "CDS" else "transcript"
            self._add_error(errors.selector_options(
                selector_id, f"{accession_type} accession without a version", options, path
            ))
            return
        gene_selectors = get_gene_selectors(selector_id, self.references[reference_id])
        if len(gene_selectors) == 1:
            self._correct_selector_id(path, selector_id, gene_selectors[0], "gene name")
            return
        if len(gene_selectors) > 1:
            options, note = self._generate_selector_suggestions(
                reference_id, self.corrected_model, gene_selectors, path, selector_id
            )
            self._add_error(errors.selector_options(selector_id, "gene", options, path, note))
            return
        if "_v" in selector_id:
            gene_name = selector_id.split("_v")[0]
            gene_selectors = get_gene_selectors(
                gene_name, self.references[reference_id]
            )
            if len(gene_selectors) == 1:
                self._correct_selector_id(
                    path, selector_id, gene_selectors[0], "gene name"
                )
                return
            if len(gene_selectors) > 1:
                options, note = self._generate_selector_suggestions(
                    reference_id, self.corrected_model, gene_selectors, path, gene_name
                )
                self._add_error(errors.selector_options(gene_name, "gene", options, path, note))
                return
        gene = get_gene_by_hgnc(selector_id, self.references[reference_id])
        gene_selectors = get_gene_selector_ids(gene) if gene else []
        if len(gene_selectors) == 1:
            self._correct_selector_id(path, selector_id, gene_selectors[0], "gene HGNC")
            return
        if len(gene_selectors) > 1:
            # Its name in the notes.
            options, note = self._generate_selector_suggestions(
                reference_id, self.corrected_model, gene_selectors, path, gene["id"]
            )
            self._add_error(errors.selector_options(selector_id, "gene HGNC", options, path, note))
            return
        self._add_error(errors.no_selector_found(reference_id, selector_id, path))

    @check_errors
    def _check_coordinate_systems(self):
        for c_s, c_s_path, r_id, _, s_id, _ in yield_reference_selector_ids_coordinate_system(
            copy.deepcopy(self.corrected_model)
        ):
            if c_s is None:
                self._handle_no_coordinate_system(c_s_path, r_id, s_id)
            elif c_s not in ["g", "c", "n", "r", "p", "m", "o"]:
                self._add_error(errors.coordinate_system_invalid(c_s, c_s_path))

    def _correct_coordinate_system(self, coordinate_system, path, correction_source):
        set_by_path(self.corrected_model, path, coordinate_system)
        self.add_info(
            infos.corrected_coordinate_system(
                coordinate_system, correction_source, path
            )
        )

    def _handle_no_coordinate_system(self, c_s_path, r_id, s_id):
        if s_id:
            c_s = get_coordinate_system_from_selector_id(self.references[r_id], s_id)
            if c_s:
                self._correct_coordinate_system(c_s, c_s_path, s_id + " selector")
                return
        c_s = get_coordinate_system_from_reference(self.references[r_id])
        if c_s:
            self._correct_coordinate_system(c_s, c_s_path, r_id + " reference")
            return
        self._add_error(errors.no_coordinate_system(c_s_path))

    def _correct_selector_id_from_coordinate_system(self, r_id, r_id_path, selector_id):
        path = tuple(list(r_id_path[:-1]) + ["selector"])
        set_by_path(self.corrected_model, path, {"id": selector_id})
        if r_id != selector_id:
            self.add_info(
                infos.corrected_selector_id("", selector_id, "coordinate system", path)
            )

    @check_errors
    def _check_coordinate_system_consistency(self):
        for c_s, c_s_path, r_id, r_path, s_id, _ in yield_reference_selector_ids_coordinate_system(
            copy.deepcopy(self.corrected_model)
        ):
            if s_id:
                c_s_s = get_coordinate_system_from_selector_id(self.references[r_id], s_id)
                if c_s_s != c_s and not (
                    (c_s_s == "c" and c_s in ["n", "r", "p"])
                    or (c_s_s == "n" and c_s == "r")
                ):
                    self._add_error(
                        errors.coordinate_system_mismatch(c_s, s_id, c_s_s, c_s_path)
                    )
            else:
                r_c_s = get_coordinate_system_from_reference(self.references[r_id])
                if (r_c_s == "n" and c_s in ["c", "g", "m"]) or (
                    r_c_s == "c" and c_s in ["g", "m"]
                ):
                    self._add_error(
                        errors.coordinate_system_mismatch(c_s, r_id, r_c_s, c_s_path)
                    )
                elif not ((r_c_s == c_s) and (c_s in ["g", "m", "p"])):
                    only_selector_id = get_only_selector_id(self.references[r_id], c_s)
                    if only_selector_id:
                        self._correct_selector_id_from_coordinate_system(
                            r_id, r_path, only_selector_id
                        )
                    elif r_c_s == "m" and c_s == "g":
                        self._correct_coordinate_system(
                            r_c_s, c_s_path, r_id + " reference"
                        )
                    elif (
                        r_c_s == "n"
                        and c_s in ("n", "r")
                        and get_first_selector_id(self.references[r_id]) is None
                    ):
                        self._correct_selector_id_from_coordinate_system(r_id, r_path, r_id)
                    else:
                        # An Ensembl transcript has a genomic model whose only
                        # transcript is the record itself: suggest its coordinate system.
                        suggestion = r_c_s
                        annotations = self.references[r_id]["annotations"]
                        if get_selectors_ids(annotations) == [annotations["id"]]:
                            suggestion = get_coordinate_system_from_selector_id(
                                self.references[r_id], annotations["id"]
                            )
                        self._add_error(
                            errors.coordinate_system_mismatch(
                                c_s, r_id, suggestion, c_s_path
                            )
                        )

    @check_errors
    def _check_selector_models(self):
        for reference_id, selector_id, path in yield_reference_selector_ids(
            self.corrected_model
        ):
            selector_model = get_internal_selector_model(
                self.references[reference_id]["annotations"], selector_id, True
            )
            # Also with one CDS slice: the chromosome models merge them (e.g., OAZ3
            # NM_016178.2 on NC_000001.11).
            if (
                self.corrected_model["coordinate_system"] in ["c", "p"]
                and selector_model.get("cds")
                and selector_model.get("exception") == "ribosomal slippage"
            ):
                self._add_error(errors.cds_slices(selector_id))
            if selector_model.get("whole_exon_transcript"):
                self.add_info(infos.whole_transcript_exon(reference_id, selector_id, path))
            # On its own record (e.g., NR_114042.1, a partial sequence) it is all there is.
            if selector_id != reference_id and (
                selector_model.get("partial") or selector_model.get("cds_partial")
            ):
                # By the transcript (e.g., for NP_060665.3, NM_018195.3), as in the index.
                transcript_id = selector_model.get("mrna_id") or selector_id
                references = get_non_partial_references(transcript_id, reference_id)
                self._add_error(
                    errors.partial_selector(
                        reference_id,
                        selector_id,
                        references,
                        self._descriptions_on(path, references),
                        path,
                    )
                )
            elif selector_model.get("sequence_mismatch"):
                self.add_info(
                    infos.mrna_genomic_difference(
                        selector_id,
                        reference_id,
                        selector_model.get("sequence_mismatch_details"),
                        get_non_partial_references(
                            selector_model.get("mrna_id") or selector_id, reference_id
                        ),
                    )
                )

    def _descriptions_on(self, path, references):
        """The corrected description on each of the references, if the selector at `path` is the main one."""
        if path != ("reference", "selector", "id"):
            return []
        # A copy of the levels changed, so the corrected model stays as it is.
        model = {**self.corrected_model, "reference": dict(self.corrected_model["reference"])}
        descriptions = []
        for other in references:
            model["reference"]["id"] = other["id"]
            descriptions.append(model_to_string(model))
        return descriptions

    @check_errors
    def _correct_variants_type(self):
        for i, v in enumerate(self.internal_indexing_model["variants"]):
            if v.get("type") == "substitution":
                if len(construct_sequence(v["inserted"], self.get_sequences())) > 1:
                    path = ["variants", i, "type"]
                    set_by_path(self.corrected_model, path, "deletion_insertion")
                    set_by_path(
                        self.internal_coordinates_model, path, "deletion_insertion"
                    )
                    set_by_path(
                        self.internal_indexing_model, path, "deletion_insertion"
                    )
                    self.add_info(
                        infos.corrected_variant_type(
                            "substitution", "deletion insertion"
                        )
                    )

    @check_errors
    def _correct_chromosome_points(self):
        for point, path in yield_sub_model(
            self.corrected_model, ["location", "start", "end"], ["point"]
        ):
            if point["position"] in ["pter", "qter"]:
                ref_id = self.corrected_model["reference"]["id"]
                sel_id = self.get_selector_id()
                c_s = get_coordinate_system(self.corrected_model, self.references)
                for ins_or_del in ["inserted", "deleted"]:
                    if ins_or_del in path:
                        ins_or_del_model = get_submodel_by_path(
                            self.corrected_model,
                            path[: path.index(ins_or_del) + 2],
                        )
                        ins_or_del_ref_id = get_reference_id(ins_or_del_model)
                        ins_or_del_sel_id = get_selector_id(ins_or_del_model)
                        ins_or_del_c_s = ins_or_del_model.get("coordinate_system")
                        if ins_or_del_ref_id:
                            ref_id = ins_or_del_ref_id
                        if ins_or_del_sel_id:
                            sel_id = ins_or_del_sel_id
                        if ins_or_del_c_s:
                            c_s = ins_or_del_c_s
                sel_model = get_internal_selector_model(
                    self.references[ref_id]["annotations"], sel_id, True
                )
                crossmap_from = crossmap_to_hgvs_setup(c_s, sel_model, degenerate=True)
                if point["position"] == "pter":
                    to_correct = 0
                else:
                    to_correct = get_sequence_length(self.references, ref_id) - 1
                corrected = point_to_hgvs(
                    {"type": "point", "position": to_correct}, **crossmap_from
                )
                set_by_path(self.corrected_model, path, corrected)
                self.add_info(infos.corrected_point(point, corrected, path))

    @check_errors
    def _correct_points(self):
        c_s = get_coordinate_system(self.corrected_model, self.references)
        crossmap_to = crossmap_to_internal_setup(c_s, self.get_selector_model())
        crossmap_from = crossmap_to_hgvs_setup(
            c_s,
            self.get_selector_model(),
            degenerate=True,
        )

        for point, path in yield_sub_model(
            self.corrected_model, ["location", "start", "end"], ["point"]
        ):
            internal = point_to_internal(point, crossmap_to)
            corrected = point_to_hgvs(internal, **crossmap_from)
            if corrected != point:
                set_by_path(self.corrected_model, path, corrected)
                self.add_info(infos.corrected_point(point, corrected, path))

    @check_errors
    def _construct_internal_coordinate_model(self):
        self.internal_coordinates_model = to_internal_coordinates(
            self.corrected_model, self.references
        )

    @check_errors
    def _construct_internal_indexing_model(self):
        self.internal_indexing_model = to_internal_indexing(
            self.internal_coordinates_model
        )

    @check_errors
    def _construct_delins_model(self):
        self.delins_model = to_delins(self.internal_indexing_model)
        if not are_sorted(self.delins_model["variants"]):
            sorted_variants, order = sort_variants(self.delins_model["variants"])
            self.delins_model["variants"] = sorted_variants
            self.corrected_model["variants"] = [self.corrected_model["variants"][i] for i in order]
            self.add_info(infos.sorted_variants(order))

    def get_sequences(self):
        """
        Retrieves a dictionary from the references with reference ids as
        keys and their corresponding sequences as values.
        """
        sequences = {k: self.references[k]["sequence"]["seq"] for k in self.references}
        return sequences

    @check_errors
    def mutate(self):
        observed_sequence = mutate(self.get_sequences(), self.delins_model["variants"])
        self.references["observed"] = {"sequence": {"seq": observed_sequence}}

    @check_errors
    def extract(self):
        _algebra_variants = algebra_variants(self.delins_model["variants"], self.get_sequences())
        ref_seq = self.references["reference"]["sequence"]["seq"]

        self.graph = LCSgraph.from_variants(ref_seq, _algebra_variants)
        algebra_extracted_variants = self.graph.canonical()

        if self.only_variants:
            algebra_model_reverse = {
                "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq, False),
            }
            algebra_model_forward = {
                "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq),
            }
        else:
            algebra_model_forward = {
                "type": self.corrected_model["type"],
                "reference": {"id": self.corrected_model["reference"]["id"]},
                "coordinate_system": "g",
                "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq),
            }
            algebra_model_reverse = {
                "type": self.corrected_model["type"],
                "reference": {"id": self.corrected_model["reference"]["id"]},
                "coordinate_system": "g",
                "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq, False),
            }

        internal = to_internal_indexing(to_internal_coordinates(algebra_model_forward, self.get_sequences()))
        internal_reverse = to_internal_indexing(to_internal_coordinates(algebra_model_reverse, self.get_sequences()))

        if self.corrected_model.get("predicted"):
            internal["predicted"] = True
            internal_reverse["predicted"] = True
        self.de_hgvs_internal_indexing_model = internal
        self.de_hgvs_internal_indexing_model_reverse = internal_reverse
        if self.only_variants:
            self.de_hgvs_model = copy.deepcopy(algebra_model_forward)

    @check_errors
    def construct_de_hgvs_coordinates_model(self):
        if self.de_hgvs_internal_indexing_model:
            to_coordinate_system = self.corrected_model.get("coordinate_system")
            if (
                self.corrected_model.get("coordinate_system") == "n"
                and get_coordinate_system_from_selector_id(
                    self.references["reference"], self.get_selector_id()
                )
                == "c"
            ):
                to_coordinate_system = "c"
                self.add_info(
                    infos.non_coding_coordinate_system_on_coding(
                        self.get_selector_id(), ["coordinate_system"]
                    )
                )
            selector_model = self.get_selector_model()
            if to_coordinate_system == "c" and selector_model.get("cds") is None:
                self._add_error(
                    errors.no_cds(
                        get_reference_id(self.corrected_model),
                        self.get_selector_id(),
                        [],
                        selector_model.get("type"),
                    )
                )
            else:
                if not self.only_variants:
                    self.de_hgvs_model = to_hgvs_locations(
                        self.de_hgvs_internal_indexing_model,
                        self.references,
                        to_coordinate_system,
                        get_selector_id(self.corrected_model),
                        True,
                    )
                    self.de_hgvs_model_reverse = to_hgvs_locations(
                        self.de_hgvs_internal_indexing_model_reverse,
                        self.references,
                        to_coordinate_system,
                        get_selector_id(self.corrected_model),
                        True,
                    )

    def construct_normalized_description(self):
        if self.de_hgvs_model:
            if self.de_hgvs_model.get("coordinate_system") == "r":
                to_rna_sequences(self.de_hgvs_model)
                to_rna_sequences(self.de_hgvs_model_reverse)
            if self.is_inverted():
                self.normalized_description = model_to_string(self.de_hgvs_model_reverse)
            else:
                self.normalized_description = model_to_string(self.de_hgvs_model)

    def construct_genomic_equivalent(self):
        from_model = self.de_hgvs_internal_indexing_model
        r_c_s = get_coordinate_system_from_reference(self.references["reference"])
        if (
            r_c_s in ("g", "m")
            and r_c_s != self.corrected_model["coordinate_system"]
            and self.corrected_model["coordinate_system"] != "r"
        ):
            converted_model = to_hgvs_locations(
                model=from_model,
                references=self.references,
                to_coordinate_system=r_c_s,
                to_selector_id=None,
                degenerate=True,
            )
            self.equivalent[r_c_s] = [{"description": model_to_string(converted_model)}]

    def construct_equivalent(self, other=None, as_description=True):
        if self.only_variants:
            return
        if other is not None:
            from_model = other
        elif self.de_hgvs_internal_indexing_model:
            from_model = self.de_hgvs_internal_indexing_model
        else:
            return
        self.construct_genomic_equivalent()

        equivalent = {}
        l_min, l_max = get_locations_min_max(from_model)
        if not (l_min and l_max):
            return

        if self.references["reference"]["annotations"].get("source") == "api_cache":
            overlapping_models = get_overlap_models(
                get_reference_id(self.corrected_model), l_min, l_max
            )
            if overlapping_models:
                self.references["reference"]["annotations"].update(overlapping_models)

        l_min, l_max = overlap_min_max(self.references["reference"], l_min, l_max)
        annotations = self.references["reference"]["annotations"]
        current_selector_id = self.get_selector_id()
        # The other overlapping selectors.
        overlapping = [
            s
            for s in yield_overlap_ids(self.references["reference"], l_min, l_max)
            if s["id"] != current_selector_id
        ]
        # Index only the overlapping selectors, preserving the first match in the full
        # model; only when to_hgvs_locations looks them up in this same reference model.
        selectors = {}
        if self.references.get(get_reference_id(from_model)) is self.references["reference"]:
            selectors = index_selector_features(annotations, {s["id"] for s in overlapping})
        for selector in overlapping:
            found = selectors.get(selector["id"])
            # The copy the conversion uses, which may not be the overlapping one.
            used = found[0] if found else selector
            # A reverse strand one from the variants shifted on that strand, per selector.
            selector_from_model = from_model
            if other is None and is_feature_inverted(used):
                selector_from_model = self.de_hgvs_internal_indexing_model_reverse
            if is_partial_selector(used):
                self.add_info(
                    infos.partial_equivalent(
                        selector["id"],
                        get_reference_id(self.corrected_model),
                        get_non_partial_references(
                            selector["id"], get_reference_id(self.corrected_model)
                        ),
                    )
                )
                continue
            if found:
                selector_c_s = coordinate_system_from_selector(found[0])
            else:
                selector_c_s = get_coordinate_system_from_selector_id(
                    self.references["reference"], selector["id"]
                )
            # equivalent_descriptions is for DNA only (g/m/c/n).
            # skip a p. selector reached via a bare gene -> CDS (for MT dna)
            if selector_c_s == "p":
                continue
            try:
                selector_model = None
                if found:
                    selector_model = get_internal_selector_model(
                        annotations, selector["id"], True, found
                    )
                converted_model = to_hgvs_locations(
                    model=selector_from_model,
                    references=self.references,
                    to_coordinate_system=selector_c_s if found else None,
                    to_selector_id=selector["id"],
                    degenerate=True,
                    selector_model=selector_model,
                )
            except TypeError:
                continue
            c_s = converted_model["coordinate_system"]
            if not equivalent.get(c_s):
                equivalent[c_s] = []

            # Of the copy the conversion used (see above).
            qualifiers = used.get("qualifiers") or {}
            e_d = {
                "description": model_to_string(converted_model)
                if as_description
                else converted_model
            }
            if c_s == "c":
                if as_description:
                    e_d["reference"] = {"selector": {"id": selector["id"]}}
                mane_tag = get_mane_tag_value(qualifiers.get("tag"))
                if mane_tag:
                    e_d["tag"] = {"id": selector["id"], "details": mane_tag}
            if as_description:
                # Its NCBI annotation releases on an assembly sequence (e.g., NM_003002.3
                # only until 2018).
                e_d.update(
                    get_transcript_annotation(
                        get_reference_id(self.corrected_model), qualifiers
                    )
                )
            equivalent[c_s].append(e_d)

        if equivalent:
            self.equivalent.update(equivalent)


    @check_errors
    def construct_protein_description(self):
        if self.de_hgvs_model.get("coordinate_system") == "c" or (
            self.de_hgvs_model.get("coordinate_system") == "r"
            and get_coordinate_system_from_selector_id(
                self.references["reference"], self.get_selector_id()
            )
            == "c"
        ):
            if self.rna and self.rna.get("errors"):
                self.protein = {"errors": self.rna["errors"]}
            else:
                protein_selector_model = get_protein_selector_model(
                    self.references["reference"]["annotations"],
                    get_selector_id(self.de_hgvs_model),
                )
                if protein_selector_model:
                    if has_recoding_translation_exception(protein_selector_model):
                        self.add_info(
                            infos.in_frame_stop_codon(self.get_selector_id())
                        )
                    p_d = get_protein_description(variants_to_delins(
                        self.de_hgvs_internal_indexing_model["variants"]
                    ),
                        self.references,
                        protein_selector_model
                    )
                    self.protein = dict(zip(["description", "reference", "predicted"], p_d[:3]))
                    if len(p_d) == 6:
                        self.protein["position_first"] = p_d[3]
                        self.protein["position_last_original"] = p_d[4]
                        self.protein["position_last_predicted"] = p_d[5]

    @check_errors
    def construct_rna_description(self):
        if self.de_hgvs_model.get("coordinate_system") in ["c", "n"]:
            self.rna = {}
            errors_splice, infos_splice = splice_sites(
                [algebra_variant_to_delins(v) for v in self.graph.local_supremal()],
                self.get_sequences(),
                self.get_selector_model(),
            )
            if infos_splice:
                self.rna["infos"] = infos_splice
            if errors_splice:
                self.rna["errors"] = errors_splice
                return

            rna_variants_coordinate = to_rna_variants(
                variants_to_delins(self.de_hgvs_internal_indexing_model["variants"]),
                self.get_sequences(),
                self.get_selector_model(),
            )
            rna_reference_model = to_rna_reference_model(
                self.references["reference"], self.get_selector_id()
            )
            rna_references = {
                get_reference_id(self.corrected_model): rna_reference_model,
                "reference": rna_reference_model,
            }

            ref_seq = rna_references["reference"]["sequence"]["seq"]
            sequences = {"reference": ref_seq}
            _algebra_variants = algebra_variants(rna_variants_coordinate, sequences)

            if _algebra_variants:
                graph = LCSgraph.from_variants(ref_seq, _algebra_variants)
                algebra_extracted_variants = graph.canonical()
            else:
                algebra_extracted_variants = []

            if self.is_inverted():
                algebra_model = {
                    "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq, False),
                }
            else:
                algebra_model = {
                    "variants": to_hgvs_dict(algebra_extracted_variants, ref_seq),
                }
            internal = to_internal_indexing(to_internal_coordinates(algebra_model, sequences))
            rna_model = to_hgvs_locations(
                {
                    "reference": self.de_hgvs_internal_indexing_model["reference"],
                    "coordinate_system": "i",
                    "variants": internal["variants"],
                },
                rna_references,
                self.de_hgvs_model.get("coordinate_system"),
                get_selector_id(self.corrected_model),
                True,
            )
            rna_model["coordinate_system"] = "r"
            rna_model["predicted"] = True
            self.rna = {"description": model_to_string(rna_model)}

    def _get_reference_id(self, model, path):
        ref_id = get_reference_id(model)
        for ins_or_del in ["inserted", "deleted"]:
            if ins_or_del in path:
                ins_or_del_ref = get_reference_id(
                    get_submodel_by_path(
                        model,
                        path[: path.index(ins_or_del) + 2],
                    )
                )
                if ins_or_del_ref:
                    ref_id = ins_or_del_ref
        return ref_id

    def _check_location_boundaries(self):
        model = self.internal_coordinates_model
        protein = self.corrected_model.get("coordinate_system") == "p"
        unit = "amino acid" if protein else "nucleotide"
        locations = yield_sub_model(model, ["location", "start", "end"], ["point"])
        for point, path in locations:
            position = point.get("position")
            if (
                point.get("uncertain")
                or not position
                or is_extension_or_frameshift_length(model, path)
            ):
                continue
            # The main reference, or another one for an inserted or deleted part.
            ref_id = "reference"
            for part in ["inserted", "deleted"]:
                if part in path:
                    part_path = path[: path.index(part) + 2]
                    part_model = get_submodel_by_path(model, part_path)
                    ref_id = get_reference_id(part_model) or ref_id
            seq = self.references[ref_id]["sequence"]["seq"]
            # An insertion may be placed just outside the sequence.
            left, right = 0, len(seq)
            if point_in_insertion(model, path):
                left, right = -1, len(seq) + 1
            if left <= position < right:
                continue
            if self.is_inverted():
                path = reverse_path(model, path)
            point_c = get_submodel_by_path(self.corrected_model, path)
            if position < left:
                error = errors.out_of_boundary_lesser(point_c, -position, path, unit)
            else:
                stop = protein and seq.endswith("*")
                length = right - 1 if stop else right
                shift = position - right + 1
                error = errors.out_of_boundary_greater(
                    point_c, shift, length, path, unit, stop
                )
            self._add_error(error)

    def _check_location_range(self):
        for location, path in yield_sub_model(
            self.internal_coordinates_model, ["location"], ["range"]
        ):
            if (
                not location["start"].get("uncertain")
                and not location["end"].get("uncertain")
            ) and get_start(location) > get_end(location):
                self._add_error(errors.range_reversed(location, path))

    def _check_genomic_point(self, point, path):
        """Checks if intronic points are provided with a g. coordinate system."""
        if point.get("offset") or point.get("outside_cds"):
            c_s = self.corrected_model.get("coordinate_system")
            for ins_or_del in ["inserted", "deleted"]:
                if ins_or_del in path:
                    ins_or_del_c_s = get_submodel_by_path(
                        self.corrected_model,
                        path[: path.index(ins_or_del) + 2],
                    ).get("coordinate_system")
                    if ins_or_del_c_s:
                        c_s = ins_or_del_c_s
            if c_s == "g":
                if point.get("offset"):
                    self._add_error(errors.offset(point, path))
                if point.get("outside_cds"):
                    self._add_error(errors.outside_cds(point, path))

    def _get_intronic_errors(self):
        """
        Find all intronic offset positions.

        Returns:
            intronic_errors: List of (ref_id, point, path, is_nested) tuples
            ref_paths: {ref_id: [path1, path2, ...]} - paths where ref_id should be replaced
        """
        intronic_errors = []
        ref_paths = {}

        for point, path in yield_sub_model(self.corrected_model, ["location", "start", "end"], ["point"]):
            if not point.get("offset"):
                continue

            ref_id = self.corrected_model["reference"]["id"]
            ref_path = ["reference", "id"]
            c_s = self.corrected_model["coordinate_system"]
            is_nested = False

            for ins_or_del in ["inserted", "deleted"]:
                if ins_or_del in path:
                    submodel = get_submodel_by_path(
                        self.corrected_model,
                        path[:path.index(ins_or_del) + 2]
                    )
                    nested_ref_id = get_reference_id(submodel)
                    if nested_ref_id:
                        ref_id = nested_ref_id
                        is_nested = True
                        ref_path = path[:path.index(ins_or_del) + 2] + ["source", "id"]
                    if submodel.get("coordinate_system"):
                        c_s = submodel["coordinate_system"]
                    break

            ref_mol_type = get_reference_mol_type(self.references[ref_id])
            if coordinate_system_from_mol_type(ref_mol_type) in ("c", "n") and c_s in ["c", "n"]:
                intronic_errors.append((ref_id, point, path, is_nested))
                ref_paths.setdefault(ref_id, []).append(ref_path)

        return intronic_errors, ref_paths

    def _get_chr_suggestions(self, intronic_errors, assembly_ids):
        """
        Get chromosome suggestions for each assembly and reference.

        Returns: {assembly_id: {ref_id: {
            'chr_id': str,
            'slices_differ': bool,
            'tag': str (optional)
        } or None}}
        """
        suggestions = {}
        unique_refs = {e[0] for e in intronic_errors}

        for assembly_id in assembly_ids:
            assembly_id_suggestions = {}
            for ref_id in unique_refs:
                chr_id = get_chromosome_from_selector(assembly_id, ref_id)
                chr_model = retrieve_reference(chr_id, ref_id)[0] if chr_id else None
                s_m = chr_model and get_internal_selector_model(chr_model["annotations"], ref_id)
                if s_m:
                    slices_differ = _slices_differ(chr_id, ref_id)
                    suggestion = {
                        'chr_id': chr_id,
                        'slices_differ': slices_differ
                    }

                    if assembly_id == "GRCh38":
                        tag = get_mane_tag(s_m)
                        if tag:
                            suggestion["tag"] = tag
                    assembly_id_suggestions[ref_id] = suggestion
            if assembly_id_suggestions:
                suggestions[assembly_id] = assembly_id_suggestions
        return suggestions

    def _check_intronic_point_no_introns(self):
        """Check for intronic positions with non-intronic references and suggest fixes."""
        intronic_errors, ref_paths = self._get_intronic_errors()
        if not intronic_errors:
            return

        assembly_ids = ("GRCh38", "T2T", "GRCh37")
        chr_suggestions = self._get_chr_suggestions(intronic_errors, assembly_ids)

        descriptions = []
        for assembly_id in assembly_ids:
            modified_model = copy.deepcopy(self.corrected_model)
            has_replacements = False

            for ref_id in ref_paths:
                suggestion = chr_suggestions.get(assembly_id, {}).get(ref_id)
                if suggestion:
                    chr_id = suggestion['chr_id']
                    has_replacements = True
                    for path in ref_paths[ref_id]:
                        set_by_path(
                            modified_model,
                            path[:-1],
                            {"id": chr_id, "selector": {"id": ref_id}}
                        )

            if has_replacements:
                descriptions.append({
                    "assembly_id": assembly_id,
                    "description": model_to_string(modified_model)
                })

        positions = {}
        for ref_id, point, path, _ in intronic_errors:
            positions.setdefault(ref_id, []).append(location_to_description(point))

        self._add_error(errors.intronic(positions, descriptions if descriptions else None, chr_suggestions))

    def _check_intronic_point_r_genomic(self, point, path):
        if point.get("offset"):
            ref_id = self.corrected_model["reference"]["id"]
            c_s = self.corrected_model["coordinate_system"]
            for ins_or_del in ["inserted", "deleted"]:
                if ins_or_del in path:
                    submodel = get_submodel_by_path(self.corrected_model, path[: path.index(ins_or_del) + 2])
                    ins_or_del_ref_id = get_reference_id(submodel)
                    if ins_or_del_ref_id:
                        ref_id = ins_or_del_ref_id
                    if submodel.get("coordinate_system"):
                        c_s = submodel["coordinate_system"]
            ref_mol_type = get_reference_mol_type(self.references[ref_id])
            if ref_mol_type == "genomic DNA" and c_s == "r":
                self._add_error(errors.intronic_rna(point, path))

    @check_errors
    def _check_exon_offsets(self):
        """
        Check if positions with offsets start from an exon boundary and if the offset direction is correct.
        """
        def _offset_upstream(offset):
            return offset.get("upstream", False) or offset.get("value", 0) < 0
        def _offset_downstream(offset):
            return offset.get("downstream", False) or offset.get("value", 0) > 0
        for point, path in yield_sub_model(self.corrected_model, ["location", "start", "end"], ["point"]):
            if not point.get("offset") or point.get("uncertain"):
                continue  # `?-65`: no position to check, reported as EUNCERTAIN
            ref_id = self.corrected_model["reference"]["id"]
            sel_id = get_selector_id(self.corrected_model)
            c_s = self.corrected_model["coordinate_system"]

            for ins_or_del in ["inserted", "deleted"]:
                if ins_or_del in path:
                    submodel = get_submodel_by_path(self.corrected_model, path[:path.index(ins_or_del) + 2])
                    nested_ref_id = get_reference_id(submodel)
                    sel_id = get_selector_id(submodel)
                    if nested_ref_id:
                        ref_id = nested_ref_id
                    if submodel.get("coordinate_system"):
                        c_s = submodel["coordinate_system"]
                    break

            ref_mol_type = get_reference_mol_type(self.references[ref_id])
            if ref_mol_type in ["genomic DNA"] and c_s in ["c", "n"] and sel_id is not None:
                s_m = get_internal_selector_model(self.references[ref_id]["annotations"], sel_id, True)
                if c_s == "c" and s_m.get("cds") is None:
                    continue  # reported as ENOCDS by _check_cds
                crossmap = crossmap_to_internal_setup(c_s, s_m)
                position = point.get("position")
                section = 0
                if point.get("outside_cds"):
                    if point["outside_cds"] == "upstream":
                        section = -1
                        position = -1 * position
                    elif point["outside_cds"] == "downstream":
                        section = 1
                is_exon_start = False
                is_exon_end = False
                point_coordinate = crossmap["crossmap_function"]((position, 0, section))
                for exon in s_m["exon"]:
                    if s_m.get("inverted"):
                        exon_start, exon_end = exon[1] - 1, exon[0]
                    else:
                        exon_start, exon_end = exon[0], exon[1] - 1
                    if point_coordinate == exon_start:
                        is_exon_start = True
                    elif point_coordinate == exon_end:
                        is_exon_end = True
                if not (is_exon_start or is_exon_end):
                    self._add_error(errors.exon_boundary(point, path))
                elif is_exon_start and _offset_downstream(point["offset"]):
                    self._add_error(errors.offset_direction(point, path))
                elif is_exon_end and _offset_upstream(point["offset"]):
                    self._add_error(errors.offset_direction(point, path))

    @check_errors
    def _check_location_extras(self):
        self._check_intronic_point_no_introns()
        self._check_exon_offsets()
        for point, path in yield_sub_model(self.corrected_model, ["location", "start", "end"], ["point"]):
            self._check_genomic_point(point, path)
            self._check_intronic_point_r_genomic(point, path)

    def _check_insertion_location(self, path):
        """
        Checks if the insertion location range is according to HGVS.
        Incorrect descriptions example:
            NM_000143.3:c.40_50insATC
        Notes:
            - One could argue to correct it to a delins. This can be done as
            a proposal in the web interface.
        :param path: Model path towards the variant ["variants", #].
        """
        v = self.internal_coordinates_model["variants"][path[1]]
        path_r = reverse_path(self.internal_coordinates_model, path) if self.is_inverted() else path
        v_r = self.input_model["variants"][path_r[1]]

        if v["location"]["type"] == "point" and not v["location"].get("uncertain"):
            self._add_error(errors.insertion_range(v_r["location"], path))

        if v["location"]["type"] == "range" and not v["location"].get("uncertain"):
            if abs(get_start(v) - get_end(v)) != 1:
                self._add_error(errors.insertion_range(v_r["location"], path))

    def _check_repeat(self, path):
        path_i = reverse_path(self.internal_indexing_model, path) if self.is_inverted() else path
        v = self.input_model["variants"][path_i[1]]
        v_i = self.internal_indexing_model["variants"][path[1]]

        inserted = v_i.get("inserted", [])
        if len(inserted) != 1:
            self._add_error(errors.repeat_not_supported(v, path))
            return

        inserted = inserted[0]
        if v["location"]["type"] == "point" and len(inserted) > 1:
            self._check_repeat_dbsnp(path, v, v_i)
            return

        repeat_seq = self._get_repeat_unit_sequence(inserted)
        if repeat_seq is None:
            self._add_error(errors.repeat_not_supported(v, path))
            return

        ref_seq = self.references["reference"]["sequence"]["seq"][get_start(v_i): get_end(v_i)]
        if self.is_inverted():
            ref_seq = reverse_complement(ref_seq)
        if len(ref_seq) % len(repeat_seq) != 0:
            self._add_error(errors.repeat_reference_sequence_length(len(ref_seq), len(repeat_seq), path))
        elif (len(ref_seq) // len(repeat_seq)) * repeat_seq != ref_seq:
            self._add_error(errors.repeat_sequences_mismatch(ref_seq, repeat_seq, path))

    def _get_repeat_unit_sequence(self, inserted):
        source = inserted.get("source")
        if inserted.get("sequence") and source == "description":
            return inserted["sequence"]
        if isinstance(source, str):
            return slice_sequence(inserted["location"], self.get_sequences()[source])
        if isinstance(source, dict) and "id" in source:
            return slice_sequence(inserted["location"], self.get_sequences()[source["id"]])
        return None

    def _check_repeat_dbsnp(self, path, v, v_i):
        ref_seq = self.references["reference"]["sequence"]["seq"]
        inserted = v_i["inserted"][0]
        start_pos = get_start(v_i)

        repeat_unit = self._get_repeat_unit_sequence(inserted)
        if repeat_unit is None:
            self._add_error(errors.repeat_sequences_mismatch("", "", path))
            return

        if self.is_inverted():
            repeat_unit = reverse_complement(repeat_unit)
            new_start = self._find_repeat_start(ref_seq, repeat_unit, start_pos)

            if new_start < start_pos:
                v_i["location"]["start"]["position"] = new_start + 1
            else:
                self._add_error(errors.repeat_sequences_mismatch("", inserted["sequence"], path))
        else:
            new_end = self._find_repeat_end(ref_seq, repeat_unit, start_pos)
            if new_end > start_pos:
                v_i["location"]["end"]["position"] = new_end
            else:
                self._add_error(errors.repeat_sequences_mismatch("", repeat_unit, path))

    def _find_repeat_start(self, ref_seq, repeat_unit, start):
        output = start
        while output >= len(repeat_unit) and ref_seq[output - len(repeat_unit) + 1: output + 1] == repeat_unit:
            output -= len(repeat_unit)
        return output

    def _find_repeat_end(self, ref_seq, repeat_unit, start):
        output = start
        while output + len(repeat_unit) <= len(ref_seq) and ref_seq[output: output + len(repeat_unit)] == repeat_unit:
            output += len(repeat_unit)
        return output

    def _check_superfluous(self, path):
        """
        Checks if any additional provided sequence/length is correct.
        Incorrect descriptions examples:
            NM_000143.3:c.45delT
            NG_012337.1:g.274ATT>T
            NM_000143.3:c.45dupT
            NM_000143.3:c.45dup4
        :param path: Model path towards "deleted" or "inserted".
        """
        v_i = self.internal_indexing_model["variants"][path[1]]
        ins_or_del = path[-1]
        sequences = self.get_sequences()
        if (
            len(v_i[ins_or_del]) == 1
            and v_i[ins_or_del][0].get("length")
            and v_i[ins_or_del][0]["length"].get("value")
        ):
            len_del = v_i[ins_or_del][0]["length"].get("value")
            len_loc = get_location_length(v_i["location"])
            if len_loc != len_del:
                self._add_error(errors.length_mismatch(len_loc, len_del, path))
        elif get_start(v_i["location"]) >= 0 and get_end(v_i["location"]) <= len(
            sequences["reference"]
        ):
            seq_ref = slice_sequence(v_i["location"], sequences["reference"])
            seq_del = construct_sequence(v_i[ins_or_del], sequences)
            if self.corrected_model.get("coordinate_system") == "r":
                seq_del = str(Seq(seq_del).transcribe().lower())
                seq_ref = str(Seq(seq_ref).transcribe().lower())
            if seq_del and seq_ref and seq_del != seq_ref:
                if self.is_inverted():
                    seq_del = reverse_complement(seq_del)
                    seq_ref = reverse_complement(seq_ref)
                    path = reverse_path(self.internal_coordinates_model, path)
                self._add_error(errors.sequence_mismatch(seq_ref, seq_del, path))

    @check_errors
    def _check_and_correct_sequences(self):
        for seq, path in yield_sub_model(
            self.corrected_model, ["sequence", "amino_acid"]
        ):
            if self.corrected_model.get("coordinate_system") in ["g", "c", "n", None]:
                if seq.upper() != seq:
                    self.add_info(infos.corrected_sequence(seq, seq.upper()))
                    set_by_path(self.corrected_model, path, seq.upper())
                    if self.is_inverted():
                        path = reverse_path(self.corrected_model, path)
                    set_by_path(self.internal_coordinates_model, path, seq.upper())
                    set_by_path(self.internal_indexing_model, path, seq.upper())
                if not is_dna(seq.upper()):
                    self._add_error(errors.no_dna(seq.upper(), path))
            elif self.corrected_model.get("coordinate_system") == "r":
                if is_dna(seq):
                    seq_rna = str(Seq(seq).transcribe()).lower()
                    self.add_info(infos.corrected_sequence(seq, seq_rna))
                    set_by_path(self.corrected_model, path, seq_rna)
                    if self.is_inverted():
                        path = reverse_path(self.corrected_model, path)
                    set_by_path(self.internal_coordinates_model, path, seq_rna)
                    set_by_path(self.internal_indexing_model, path, seq_rna)
                else:
                    seq_lower = seq.lower()
                    if seq_lower != seq:
                        self.add_info(infos.corrected_sequence(seq, seq_lower))
                    if not is_rna(seq_lower):
                        self._add_error(errors.no_rna(seq_lower, path))

    @check_errors
    def _check_location_amino_acids(self):
        sequences = self.get_sequences()
        for point, path in yield_sub_model(
            self.internal_coordinates_model, ["location", "start", "end"], ["point"]
        ):
            ref_id = self._get_reference_id(self.internal_indexing_model, path)
            if (
                point.get("amino_acid")
                and point.get("position") is not None
                and sequences[ref_id][point["position"]] != point["amino_acid"]
            ):
                self._add_error(
                    errors.amino_acid_mismatch(
                        point["amino_acid"], sequences[ref_id][point["position"]], path
                    )
                )

    def _check_cds(self):
        for c_s, _, r_id, _, s_id, s_p in yield_reference_selector_ids_coordinate_system(self.corrected_model):
            if c_s in ["c", "r"] and r_id in self.references:
                s_m = get_internal_selector_model(self.references[r_id]["annotations"], s_id)
                if s_m and s_m.get("type") == "mRNA" and s_m.get("cds") is None:
                    self._add_error(errors.no_cds(r_id, s_id, s_p, s_m.get("type")))

    def _check_variants(self):
        if self.corrected_model.get("variants"):
            for i, v in enumerate(self.corrected_model["variants"]):
                if v.get("type") == "repeat":
                    if len(v.get("inserted", [])) == 1:
                        if v["inserted"][0].get("repeat_number") is None:
                            self._add_error(errors.variant_not_supported(v, "", []))

    def _insertions_same_location(self):
        insertions = {}
        variants = self.internal_coordinates_model["variants"]
        for i, v in enumerate(variants):
            if v.get("type") == "insertion":
                s_e = (get_start(v), get_end(v))
                if s_e not in insertions:
                    insertions[s_e] = []
                insertions[s_e].append(i)
        for insertion in insertions.values():
            if len(insertion) > 1:
                return True
        return False

    @check_errors
    def check(self):
        self._check_location_boundaries()
        self._check_location_range()
        self._check_location_amino_acids()
        for i, v in enumerate(self.internal_coordinates_model["variants"]):
            if v.get("deleted"):
                self._check_superfluous(["variants", i, "deleted"])

            if v.get("type") in ["duplication", "inversion"] and v.get("inserted"):
                self._check_superfluous(["variants", i, "inserted"])

            if v.get("type") == "insertion":
                self._check_insertion_location(["variants", i])

            if v.get("type") == "repeat":
                self._check_repeat(["variants", i])
        if (
            is_overlap(self.internal_indexing_model["variants"])
            or self._insertions_same_location()
        ):
            self._add_error(errors.overlap())

    @check_errors
    def pre_conversion_checks(self):
        self._check_selectors_in_references()
        self._check_coordinate_systems()
        self._check_coordinate_system_consistency()
        self._check_selector_models()
        self._rna()
        self._check_location_extras()
        if contains_uncertain(self.corrected_model):
            self._add_error(errors.uncertain())
        if contains_insert_length(self.corrected_model):
            self._add_error(errors.inserted_length())
        self._check_cds()
        self._check_variants()

    def assembly_checks(self):
        def _set_new_ids(path, chromosome_id):
            reference_part = get_submodel_by_path(self.corrected_model, path[:-1])
            new_reference_part = {"id": chromosome_id}
            if reference_part.get("selector") and reference_part["selector"].get(
                "selector"
            ):
                new_reference_part["selector"] = reference_part["selector"]["selector"]
            set_by_path(self.corrected_model, path[:-1], new_reference_part)

        for r_id, path in yield_reference_ids(self.corrected_model):
            a_id = get_assembly_id(r_id)
            if a_id is None:
                continue
            s_id = get_selector_id(
                get_submodel_by_path(self.corrected_model, path[:-2])
            )
            resolved = resolve_reference_id(r_id, s_id)
            if resolved:
                _set_new_ids(path, resolved["accession"])
                self.add_info(infos.assembly_chromosome_to_id(r_id, s_id, resolved["accession"]))
                if "refseq" in resolved:  # the GenBank sequence also has a RefSeq accession
                    self.add_info(
                        infos.refseq_available(resolved["accession"], resolved["refseq"], path)
                    )
            else:
                chromosome_id = get_chromosome_from_selector(a_id, s_id)
                if chromosome_id:
                    set_by_path(self.corrected_model, path, chromosome_id)
                    self.add_info(
                        infos.assembly_chromosome_to_id(r_id, s_id, chromosome_id)
                    )
                    if chromosome_id not in ASSEMBLIES[a_id].values():
                        # E.g., a patch, if the transcript is partial on the chromosome.
                        partial = [
                            r["id"] for r in get_transcript_references(s_id)
                            if r.get("partial") and r["id"] in ASSEMBLIES[a_id].values()
                        ]
                        if partial:
                            self.add_info(
                                infos.partial_on_chromosome(s_id, partial[0], chromosome_id)
                            )
                else:
                    # Instead of retrieving the assembly name (see _process_reference).
                    assemblies = _get_selector_assemblies(s_id) if s_id else []
                    # Annotated there after all (e.g., the chromosome lookup failed).
                    if a_id in {get_assembly_id(assembly) for assembly in assemblies}:
                        assemblies = []
                    self._add_error(errors.not_in_assembly(r_id, s_id, assemblies, path))
                    self.not_in_assembly_paths.add(path)

    def to_internal_indexing_model(self):
        self._construct_internal_coordinate_model()
        self._construct_internal_indexing_model()

    def remove_superfluous_selector(self):
        if (
            not self.only_variants
            and self.de_hgvs_model
            and self.de_hgvs_model["reference"].get("selector")
            and self.de_hgvs_model["reference"]["selector"]["id"]
            == self.de_hgvs_model["reference"]["id"]
        ):
            self.de_hgvs_model["reference"].pop("selector")

    @check_errors
    def only_equals(self):
        for variant in self.internal_coordinates_model["variants"]:
            if variant.get("type") != "equal":
                return False
        return True

    @check_errors
    def no_operation(self):
        if self.internal_coordinates_model.get("variants") is None:
            return True
        for variant in self.internal_coordinates_model["variants"]:
            if variant.get("type") is not None:
                return False
        return True

    @check_errors
    def _rna(self):
        if self.corrected_model.get("coordinate_system") == "r":
            rna_reference_model = to_rna_reference_model(
                self.references["reference"], self.get_selector_id()
            )
            self.references["reference"] = rna_reference_model
            self.references[get_reference_id(self.corrected_model)] = (
                rna_reference_model
            )

    def _check_amino_acids(self):
        for sequence, _ in yield_values(self.corrected_model, ["sequence", "amino_acid"]):
            seq_1a = str(seq1(sequence))
            seq_3a = str(seq3(sequence))
            if not (sequence == str(seq3(seq_1a))) != (sequence == str(seq1(seq_3a))):
                self._add_error(
                    {
                        "code": "EAA",
                        "details": f"Sequence '{sequence}' is a mix of 1 and 3 letter amino acids.",
                    }
                )

    def _add_protein_stop(self, reference_id):
        # Protein sequences exclude the stop codon, HGVS numbers it (e.g. `Ter110`).
        seq = self.references["reference"]["sequence"]["seq"]
        if not seq.endswith("*"):
            self.references = copy.deepcopy(self.references)
            self.references["reference"]["sequence"]["seq"] = seq + "*"
            self.references[reference_id]["sequence"]["seq"] = seq + "*"

    def _is_extension(self):
        variants = self.corrected_model["variants"]
        return len(variants) == 1 and variants[0].get("type") == "extension"

    @check_errors
    def _check_extension(self):
        reason = self._extension_error()
        if reason:
            variant = self.corrected_model["variants"][0]
            self._add_error(errors.invalid_extension(variant, reason, ["variants", 0]))

    def _extension_error(self):
        """
        Only the extension start can be checked on a protein reference:
        `Met1` (p.Met1ext-5) or the stop codon (p.Ter110GlnextTer17).
        """
        variant = self.internal_coordinates_model["variants"][0]
        corrected = self.corrected_model["variants"][0]
        seq = self.references["reference"]["sequence"]["seq"]
        position = variant["location"].get("position")  # None for a range
        start = location_to_description(corrected["location"])
        length = corrected["inserted"][-1].get("location", {})
        if length.get("outside_cds") == "upstream":
            if position != 0 or seq[0] != "M":
                return f"an N-terminal extension starts at `Met1`, not at `{start}`"
            if not length.get("position"):
                return "the new initiation position must be negative, not zero"
            return None
        # The parser always gives the new amino acid(s) and the new stop.
        sequences = [i["sequence"] for i in variant["inserted"] if "sequence" in i]
        new_aa, new_stop = sequences
        if position != len(seq) - 1 or not seq.endswith("*"):
            return f"a C-terminal extension starts at the stop codon, not at `{start}`"
        if len(new_aa) != 1 or new_aa == "*":
            return f"the stop codon must become one amino acid, not `{seq3(new_aa)}`"
        if new_stop != "*":
            return f"the extension must end with `Ter`, not `{seq3(new_stop)}`"
        if length.get("type") != "point" or not (
            length.get("uncertain") or length.get("position")
        ):
            return "the extension length must be a positive number or `?`"
        return None

    def _check_supported_variants(self, model):
        for i, variant in enumerate(model["variants"]):
            if variant.get("type") in ["frame_shift", "extension"]:
                self._add_error(
                    errors.variant_not_supported(
                        variant, variant["type"], ["variants", i]
                    )
                )

    @check_errors
    def _convert_amino_acids(self):
        convert_amino_acids(self.internal_indexing_model, "1a")
        convert_amino_acids(self.internal_coordinates_model, "1a")

    def _back_translate(self):
        reference_id = get_reference_id(self.corrected_model)
        selector_id = self.get_selector_id()
        if not selector_id:
            cds_id = reference_id
            try:
                mrna_id = get_cds_to_mrna(cds_id)
            except (RequestErrors, Http400, ValueError):
                self.add_info(infos.no_back_translation(
                    cds_id, "its transcript could not be looked up; please try again later"))
                return []
            if mrna_id and len(mrna_id) >= 1:
                mrna_id = mrna_id[-1]
        else:
            mrna_id = get_reference_id(self.corrected_model)
            cds_id = self.get_selector_id()

        if not mrna_id:
            self.add_info(infos.no_back_translation(cds_id, "no transcript encoding it was found"))
            return []
        mrna_model = retrieve_reference(mrna_id, cds_id)[0]
        if mrna_model is None:
            self.add_info(infos.no_back_translation(
                cds_id, f"its transcript {mrna_id} could not be retrieved; please try again later"))
            return []
        cds_seq = slice_to_selector(mrna_model, cds_id, True, True)
        bt = BackTranslate()
        translated_vars = []
        for variant in self.internal_indexing_model["variants"]:
            if variant.get("type") == "substitution":
                if variant["inserted"][0]["sequence"] in ["X", "Xaa"]:
                    # TODO: Add error message.
                    return []
                cds_start = get_start(variant) * 3
                cds_end = get_end(variant) * 3
                bt_options = bt.with_dna(cds_seq[cds_start:cds_end], variant["inserted"][0]["sequence"])
                dna_var_options = []
                for offset in bt_options:
                    for v in bt_options[offset]:
                        dna_var_options.append(f"{cds_start + offset + 1}{v[0]}>{v[1]}")
                translated_vars.append(dna_var_options)
            else:
                # TODO: Add error message.
                return []
        if cds_id == mrna_id or not selector_id:
            reference = f"{mrna_id}"
        elif selector_id:
            s_m = self.get_selector_model()
            if s_m:
                mrna_id = s_m.get("mrna_id")
            if mrna_id is None and s_m.get("type") in ("mRNA", "gene"):
                mrna_id = s_m["id"]
            if mrna_id is None:
                self.add_info(infos.no_back_translation(
                    cds_id, f"it has no annotated transcript in {reference_id}"))
                return []
            if reference_id == mrna_id:
                reference = f"{mrna_id}"
            elif (
                    reference_id.startswith("LRG_") and
                    len(reference_id) > 4 and
                    reference_id[4:].isdigit() and
                    mrna_id and
                    mrna_id[0] == "t" and
                    len(mrna_id) > 1 and mrna_id[1:].isdigit()
            ):
                reference = f"{reference_id}{mrna_id}"
            else:
                reference = f"{reference_id}({mrna_id})"
        bt_descriptions = []
        for t in itertools.product(*translated_vars):
            if len(t) > 1:
                bt_descriptions.append(f"{reference}:c.([{';'.join(t)}])")
            elif len(t) == 1:
                bt_descriptions.append(f"{reference}:c.({t[0]})")
        self.back_translated_descriptions = bt_descriptions

    def normalize_protein(self):
        reference_id = self.corrected_model["reference"]["id"]
        self._check_amino_acids()
        if self.errors:
            return
        if self.get_selector_id():
            # Convert references to protein model
            p_seq = get_protein_sequence(
                self.references["reference"], self.get_selector_model()
            )
            self.references = copy.deepcopy(self.references)
            self.references["reference"]["sequence"]["seq"] = p_seq
            self.references[reference_id]["sequence"]["seq"] = p_seq
            cds_id = self.get_selector_model().get("cds_id")
            if cds_id:
                self._correct_selector_id(["reference", "selector", "id"], self.get_selector_id(), cds_id, "the annotations")
        else:
            self._add_protein_stop(reference_id)

        self.to_internal_indexing_model()
        self._convert_amino_acids()
        self._correct_variants_type()
        self._check_and_correct_sequences()
        self.check()
        if self._is_extension():
            self._check_extension()
        else:
            self._check_supported_variants(self.corrected_model)

        if self.errors:
            return

        if self.only_equals() or self.no_operation() or self._is_extension():
            self.de_hgvs_model = copy.deepcopy(self.corrected_model)
            convert_amino_acids(self.de_hgvs_model, "1a")

            convert_amino_acids(self.de_hgvs_model, "3a")
            self.references["observed"] = {
                "sequence": {"seq": self.references["reference"]["sequence"]["seq"]}
            }
        else:
            observed_sequence = mutate(
                self.get_sequences(),
                to_delins(self.internal_indexing_model)["variants"],
            )
            if "*" in observed_sequence:
                # Up to and including the first stop, which in_frame_description uses.
                observed_sequence = observed_sequence.split('*', maxsplit=1)[0] + "*"
            self.references["observed"] = {"sequence": {"seq": observed_sequence}}
            reference_sequence = self.references["reference"]["sequence"]["seq"]
            p_variant = in_frame_description(reference_sequence, observed_sequence)[0]
            # The stop codon is lost, but the protein extractor gives no extension.
            if (
                reference_sequence.endswith("*")
                and "*" not in observed_sequence
                and "ext" not in p_variant
            ):
                self._add_error(errors.stop_codon_loss(self.corrected_model["variants"]))
                return
            self.de_hgvs_model = {
                "reference": {"id": reference_id},
                "coordinate_system": "p",
                "type": "description_protein",
                "variants": to_model(p_variant, "p_variants")
            }
            if self.get_selector_id():
                self.de_hgvs_model["reference"]["selector"] = {"id": self.get_selector_id()}
            if self.corrected_model.get("predicted") is True:
                self.de_hgvs_model["predicted"] = True
        self.normalized_description = model_to_string(self.de_hgvs_model)
        equivalent_1a_model = copy.deepcopy(self.de_hgvs_model)
        convert_amino_acids(equivalent_1a_model, "1a")
        self.equivalent = {"p": [{"description": model_to_string(equivalent_1a_model)}]}
        self._back_translate()

    def ensembl_model_with_no_offset(self):
        ref_id = self._get_reference_id(self.corrected_model, [])
        if ref_id and ref_id.startswith("ENS"):
            if (
                self.references.get("reference")
                and self.references["reference"].get("annotations")
                and self.references["reference"]["annotations"].get("qualifiers")
            ):
                offset = self.references["reference"]["annotations"]["qualifiers"].get("location_offset")
                if self.de_hgvs_internal_indexing_model:
                    model = copy.deepcopy(self.de_hgvs_internal_indexing_model)
                    for location, path in yield_values(model, ["position"]):
                        set_by_path(model, path, location + offset)
                    return model
        return None

    def _ensembl_to_ncbi_id(self):
        ref_id = self._get_reference_id(self.corrected_model, [])
        if ref_id and ref_id.startswith("ENS"):
            if (
                self.references.get("reference")
                and self.references["reference"].get("annotations")
                and self.references["reference"]["annotations"].get("qualifiers")
                and self.references["reference"]["annotations"]["qualifiers"].get("chromosome_number")
                and self.references["reference"]["annotations"]["qualifiers"].get("assembly_name")
            ):
                return get_assembly_chromosome_accession(
                    self.references["reference"]["annotations"]["qualifiers"]["assembly_name"],
                    self.references["reference"]["annotations"]["qualifiers"]["chromosome_number"]
                )
        return None

    def ensembl_model_to_ncbi(self, model):
        ncbi_id = self._ensembl_to_ncbi_id()
        if ncbi_id:
            ncbi_model = copy.deepcopy(model)
            ncbi_model["reference"]["id"] = ncbi_id
            return ncbi_model
        return None

    @check_errors
    def mrna_genomic_info(self):
        if (
            not self.references
            or self.only_variants
            or self.corrected_model.get("type") == "description_protein"
        ):
            return
        ref_id = get_reference_id(self.corrected_model)
        if (
            ref_id
            and get_reference_mol_type(self.references[ref_id]) == "mRNA"
            and self.corrected_model["coordinate_system"] == "c"
            and (ref_id.startswith("NM_") or ref_id.startswith("XM_"))
        ):
            self.add_info(infos.mrna_genomic_tip())

    def to_delins(self):
        self.assembly_checks()
        self.retrieve_references()
        self.pre_conversion_checks()

        if self.corrected_model.get("type") == "description_protein":
            reference_id = self.corrected_model["reference"]["id"]
            self._check_amino_acids()
            if self.errors:
                return
            if self.get_selector_id():
                # Convert references to protein model
                p_seq = get_protein_sequence(
                    self.references["reference"], self.get_selector_model()
                )
                self.references = copy.deepcopy(self.references)
                self.references["reference"]["sequence"]["seq"] = p_seq
                self.references[reference_id]["sequence"]["seq"] = p_seq
                cds_id = self.get_selector_model().get("cds_id")
                if cds_id:
                    self._correct_selector_id(["reference", "selector", "id"],
                                              self.get_selector_id(), cds_id,
                                              "the annotations")
            else:
                self._add_protein_stop(reference_id)

            self.to_internal_indexing_model()
            self._convert_amino_acids()
            self._correct_variants_type()
            self._check_and_correct_sequences()
            self.check()
            self._check_supported_variants(self.corrected_model)

            if self.errors:
                return

        else:
            self._correct_chromosome_points()
            self.to_internal_indexing_model()
            self._correct_variants_type()
            self._correct_points()
            self._check_and_correct_sequences()

            self.check()
        self._construct_delins_model()

    def normalize_only_equals_or_no_operation(self):
        self.de_hgvs_internal_indexing_model = self.internal_indexing_model
        self.de_hgvs_internal_indexing_model_reverse = self.internal_indexing_model
        self.references["observed"] = {
            "sequence": {"seq": self.references["reference"]["sequence"]["seq"]}
        }
        self.construct_de_hgvs_coordinates_model()
        self.construct_normalized_description()
        self.construct_equivalent()

    def normalize(self, include_extras=True):
        self.assembly_checks()
        self.retrieve_references()
        self.pre_conversion_checks()

        if self.corrected_model.get("type") == "description_protein":
            self.normalize_protein()
        else:
            self._correct_chromosome_points()
            self.to_internal_indexing_model()
            self._correct_variants_type()
            self._correct_points()
            self._check_and_correct_sequences()

            self.check()
            self._construct_delins_model()
            self.mrna_genomic_info()

            if self.only_equals() or self.no_operation():
                self.normalize_only_equals_or_no_operation()
            else:
                self.extract()
                self.construct_de_hgvs_coordinates_model()
                self.construct_normalized_description()
                if include_extras:
                    self.construct_rna_description()
                    self.construct_protein_description()
                    self.construct_equivalent()

            self.remove_superfluous_selector()
        # self.print_models_summary()

    def output(self):
        output = {}
        if self.input_description:
            output["input_description"] = self.input_description
        if self.input_model:
            output["input_model"] = self.input_model
        if self.only_variants:
            output["only_variants"] = self.only_variants
            if self.sequence:
                output["sequence"] = self.sequence
        if self.corrected_model:
            output["corrected_model"] = self.corrected_model
            output["corrected_description"] = model_to_string(self.corrected_model)
        if self.normalized_description:
            output["normalized_description"] = self.normalized_description
        if self.de_hgvs_model:
            output["normalized_model"] = self.de_hgvs_model
        if self.chromosomal_descriptions:
            output["chromosomal_descriptions"] = self.chromosomal_descriptions
        if self.protein:
            output["protein"] = self.protein
        if self.rna:
            output["rna"] = self.rna
        if self.equivalent:
            output["equivalent_descriptions"] = self.equivalent
        if self.errors:
            output["errors"] = self.errors
        if self.infos:
            output["infos"] = self.infos
        if self.graph:
            selector = self.get_selector_model()
            if selector:
                if selector.get("exon") and selector.get("cds"):
                    selector = (selector.get("exon"), selector.get("cds")[0], self.is_inverted())
                elif selector.get("exon") and selector.get("cds") is None:
                    selector = (selector.get("exon"), self.is_inverted())
            output["dot"] = graph_to_dot(self.graph, self.sequence, selector, edges_limit=200)

            if self.only_variants:
                output["supremal"] = {
                    "hgvs": to_hgvs(self.graph.supremal(), self.sequence),
                    "spdi": to_spdi(self.graph.supremal(), self.sequence),
                }
            else:
                c_s = self.corrected_model["coordinate_system"]
                ref = f"{self.corrected_model['reference']['id']}"
                if self.corrected_model["reference"].get("selector"):
                    ref += f"({self.corrected_model['reference']['selector']['id']})"
                output["supremal"] = {
                    "hgvs": f"{ref}:{c_s}.{to_hgvs(self.graph.supremal(), self.sequence, selector)}",
                    "spdi": to_spdi(self.graph.supremal(), self.corrected_model['reference']['id'])
                }
            if self.graph.local_supremal() and self.sequence:
                local_supremal_hgvs = [to_hgvs(l_s, self.sequence, selector) for l_s in self.graph.local_supremal()]
                if len(local_supremal_hgvs) == 1:
                    variants = local_supremal_hgvs[0]
                else:
                    if selector and selector[-1]:
                        variants = f"[{';'.join(reversed(local_supremal_hgvs))}]"
                    else:
                        variants = f"[{';'.join(local_supremal_hgvs)}]"
                if self.only_variants:
                    output["local_supremal"] = {
                        "hgvs": f"{variants}"}
                else:
                    output["local_supremal"] = {
                        "hgvs": f"{ref}:{c_s}.{variants}"}
                    output["view_local_supremal"] = view_delins(
                        [algebra_variant_to_delins(v) for v in self.graph.local_supremal()],
                        [to_model(v, "variant") for v in local_supremal_hgvs],
                        self.get_sequences(),
                        invert=False if selector is None else selector[-1]
                    )
                    output["influence"] = [(v.start, v.end) for v in self.graph.local_supremal()]

        if self.get_selector_model() and self.is_selector_model_valid():
            s_m = self.get_selector_model()
            output["selector_short"] = convert_selector_model(s_m)
            tag = get_mane_tag(s_m)
            if tag:
                output["tag"] = tag
            if s_m.get("gene_id"):
                output["gene_id"] = s_m["gene_id"]

        if self.back_translated_descriptions:
            output["back_translated_descriptions"] = self.back_translated_descriptions
        return output

    def print_models_summary(self):
        print("------")
        if self.input_description:
            print(self.input_description)

        if self.corrected_model:
            print("- Corrected model")
            print(model_to_string(self.corrected_model))
        else:
            print("- No corrected model")

        if self.internal_coordinates_model:
            print("- Internal coordinates model")
            print(model_to_string(self.internal_coordinates_model))
        else:
            print("- No internal coordinates model")

        if self.internal_indexing_model:
            print("- Internal indexing model")
            print(model_to_string(self.internal_indexing_model))
        else:
            print("- No internal_indexing_model")

        if self.delins_model:
            print("- Delins model")
            print(model_to_string(self.delins_model))
        else:
            print("- No delins model")

        if self.de_model:
            print("- De model")
            print(model_to_string(self.de_model))
        else:
            print("- No de_model")

        if self.de_hgvs_internal_indexing_model:
            print("- De hgvs internal indexing model")
            print(model_to_string(self.de_hgvs_internal_indexing_model))
        else:
            print("- De hgvs internal indexing model")

        if self.de_hgvs_coordinate_model:
            print("- De hgvs coordinate model")
            print(model_to_string(self.de_hgvs_coordinate_model))
        else:
            print("- No de_hgvs_coordinate_model")

        if self.de_hgvs_model:
            print("- De hgvs model")
            print(model_to_string(self.de_hgvs_model))
        else:
            print("- No de hgvs model")
        if self.errors:
            print("---\nErrors:")
            print(self.errors)
        if self.infos:
            print("---\nInfos:")
            print(self.infos)
        print("------")

    def get_reference_summary(self):
        return {
            "sequence_length": get_sequence_length(self.references, "reference"),
            "selector_ids": len(
                get_selectors_ids(self.references["reference"]["annotations"])
            ),
        }

    def __str__(self):
        return self.input_description


def normalize(description_to_normalize):
    description = Description(description_to_normalize)
    description.normalize()
    return description.output()
