import json
import re
from functools import wraps
from typing import Any, get_origin

import dateutil
from flask import Blueprint, current_app, request, Response
from flask_restx import Resource
from pydantic import BaseModel, ValidationError
from pydantic.fields import FieldInfo
from werkzeug.exceptions import BadRequest

from api.genomic import genomic
from api.system.system import digby_protected
from api.vdjbase import vdjbase
from app import vdjbase_dbs, genomic_dbs
from schema.models import Enum, date, Ontology, ErrorResponse, SpeciesResponse, Dataset, DatasetsResponse, SubjectDataset, \
    SubjectDatasetResponse, Sample, SampleMetadataResponse, Repertoire, DataProcessing, SampleProcessing, CellProcessing, \
    NucleicAcidProcessing, SequencingRun, LibraryGenerationMethod, TemplateClass, CompleteSequences, PhysicalLinkage, \
    SequencingData, FileTypeEnum, ReadDirectionEnum, PairedReadDirectionEnum, Subject, SexEnum, SubjectGenotype, \
    GenotypeSet, Diagnosis, Study, KeywordsStudyEnum, GenotypeClassListItem, AllSubjectsGenotypeResponse, \
    AllSamplesMetadataResponse, PCRTarget

# Substitute values for the plain (non-annotated, non-generic) types a source row can
# leave empty. Anything else is left as-is rather than guessing.
PRIMITIVE_DEFAULTS = {bool: False, int: 0, float: 0.0, str: '', list: [], dict: {}}

api_bp = Blueprint('api_v1', __name__)


def json_response(body):
    """Serialize an already-plain payload as an ``application/json`` response."""
    return Response(json.dumps(body, indent=4), mimetype='application/json')


def model_json_response(model):
    """Serve a pydantic model's ``model_dump_json()`` bytes as ``application/json``.

    Issue #126: success bodies used to be returned as the bare JSON *string* from
    ``model_dump_json()``, which Flask declares ``text/html`` -- the same defect #114
    fixed for the error envelopes. The body stays exactly the bytes ``model_dump_json()``
    produced and only the declared content type changes: routing these documents through
    :func:`custom_jsonify` instead would re-encode them (``json.dumps`` with ``indent=4``
    and the encoder's own enum/date handling), which changes the body. The explicit
    mimetype is therefore the route, with :func:`json_response` and :func:`custom_jsonify`
    as the namespace's only other way to declare ``application/json``.
    """
    return Response(model.model_dump_json(), mimetype='application/json')


def custom_jsonify(obj):
    """Custom JSON encoder for special object types."""

    def encode_obj(o):
        if isinstance(o, Enum):
            return o.value
        if isinstance(o, BaseModel):
            return o.model_dump()
        if isinstance(o, date):
            return o.isoformat()
        if isinstance(o, dict):
            return {k: encode_obj(v) for k, v in o.items()}
        if isinstance(o, list):
            return [encode_obj(i) for i in o]
        return o

    return json_response(encode_obj(obj))


def error_jsonify(message, status_code):
    """Build a (response, status) pair carrying the API's single-key error envelope.

    Issue #114: error bodies used to be returned as the JSON string from
    ``ErrorResponse(...).model_dump_json()``, which Flask declares ``text/html``, while
    ``handle_model_validation_errors`` answered the very same envelope as
    ``application/json``. Both now declare ``application/json``, and only the status and
    the message vary: the envelope is always ``{"message": ...}``.

    The envelope is encoded here rather than through :func:`custom_jsonify` on purpose.
    The failure being answered may itself be a serialization failure, and the #84
    contract -- that such a failure is answered with this stable envelope instead of
    escaping the view -- is pinned by a test that mocks ``custom_jsonify`` wholesale.
    Encoding the envelope directly keeps it independent of the encoder it reports on.
    """
    return json_response(ErrorResponse(message=message).model_dump()), status_code


def handle_model_validation_errors(func):

    @wraps(func)
    def wrapper(*args, **kwargs):
        try:
            return func(*args, **kwargs)
        except ValidationError as error:
            details = '; '.join(f"{'.'.join(str(part) for part in item['loc'])}: {item['msg']}"
                                for item in error.errors(include_input=False, include_context=False, include_url=False))
            message = f'Invalid response data: {details}'
            current_app.logger.error('%s: %s', error.title, message)
            return error_jsonify(message, 500)

    return wrapper


def common_lookup(binomial):
    for lookup_db in [genomic_dbs, vdjbase_dbs]:
        for species, datasets in lookup_db.items():
            for ds_name, ds_data in datasets.items():
                if ds_data.binomial == binomial:
                    return species
    return None


@api_bp.route('/<type>/species', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_species(type):
    """Get species list based on type."""
    if type not in ['genomic', 'airrseq']:
        # Issue #111: rejected client input is a client error (#47 approved 400), not a server error.
        return error_jsonify("dataset type not valid", 400)

    species_list = []
    ontology_list = []

    lookup_dbs = genomic_dbs if type == "genomic" else vdjbase_dbs
    for sp, datasets in lookup_dbs.items():
        for ds_name, ds_data in datasets.items():
            if sp not in species_list:
                species_list.append(sp)
                ontology_obj = Ontology(id=ds_data.taxid, label=ds_data.binomial)
                ontology_list.append(ontology_obj)

    species_response_obj = SpeciesResponse(species=ontology_list)

    try:
        # Issue #126: the document bytes are unchanged; only the declared content type moves.
        return model_json_response(species_response_obj), 200
    except ValidationError:
        raise
    except Exception:
        # Issue #83: log server-side; a stable message keeps exception text out of the body.
        current_app.logger.exception('Error serializing the species response')
        return error_jsonify('Unable to list species', 500)


@api_bp.route('/<type>/datasets/<species>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_species_datasets(type, species):
    """Get datasets for a species based on type."""
    if type not in ['genomic', 'airrseq']:
        # Issue #111: rejected client input is a client error (#47 approved 400), not a server error.
        return error_jsonify("dataset type not valid", 400)

    dataset_list = []
    lookup_dbs = genomic_dbs if type == "genomic" else vdjbase_dbs

    for _, datasets in lookup_dbs.items():
        for ds_name, ds_data in datasets.items():
            if ds_data.binomial == species:
                locus = ds_name
                dataset_obj = Dataset(dataset=locus, locus=locus, type=type, revision_date=ds_data.created)
                dataset_list.append(dataset_obj)

    dataset_response = DatasetsResponse(datasets=dataset_list)
    try:
        # Issue #126: the document bytes are unchanged; only the declared content type moves.
        return model_json_response(dataset_response), 200
    except ValidationError:
        raise
    except Exception:
        # Issue #83: log server-side; a stable message keeps exception text out of the body.
        current_app.logger.exception('Error serializing the dataset response')
        return error_jsonify('Unable to list datasets', 500)


@api_bp.route('/<type>/subjects/<species>/<dataset>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_subject_datasets(type, species, dataset):
    """Get subject datasets for a species and dataset based on type."""
    species = common_lookup(species)

    if not species:
        # Issue #111: an unresolved species token is rejected input, like the dataset-type checks.
        return error_jsonify("species not found", 400)

    if type not in ['genomic', 'airrseq']:
        # Issue #117: rejected client input is a client error (#47 approved 400), not a server error.
        # The dispatch below has no fallback branch, so an unsupported type would fall through
        # both of them and return None from the view.
        return error_jsonify("dataset type not valid", 400)

    if type == "genomic":
        try:
            subjects_list = genomic.SubjectsAPI(Resource)
            subjects_list = subjects_list.get(species, dataset)[0]
            dataset_list = []
            for sample in subjects_list.get('samples'):
                subject_identifier = '_'.join(sample['sample_name'].rsplit('_', 1)[:-1])

                subject_dataset_obj = SubjectDataset(id=sample['sample_id'],
                                                     study_name=sample['study_name'],
                                                     subject_identifier=subject_identifier,
                                                     sample_identifier=sample['sample_name'],
                                                     dataset=sample['dataset'])
                dataset_list.append(subject_dataset_obj)
            subject_dataset_response_obj = SubjectDatasetResponse(subject_datasets=dataset_list)
            # Issue #126: the document bytes are unchanged; only the declared content type moves.
            return model_json_response(subject_dataset_response_obj), 200

        except ValidationError:
            raise
        except Exception:
            # Issue #83: log server-side; a stable message keeps exception text out of the body.
            current_app.logger.exception('Error assembling subject datasets')
            return error_jsonify('Unable to assemble subject datasets', 500)

    elif type == "airrseq":
        try:
            subjects_list = vdjbase.SamplesApi(Resource)
            request.args = {'cols': '["sample_name", "study_id", "subject_id"]'}
            subjects_list = subjects_list.get(species, dataset)[0]
            dataset_list = []
            for sample in subjects_list.get('samples'):
                subject_dataset_obj = SubjectDataset(id=sample['sample_name'],
                                                     study_name=sample['study_id'],
                                                     subject_identifier=sample['subject_id'],
                                                     sample_identifier=sample['sample_id'],
                                                     dataset=sample['dataset'])
                dataset_list.append(subject_dataset_obj)
            subject_dataset_response_obj = SubjectDatasetResponse(subject_datasets=dataset_list)
            # Issue #126: the document bytes are unchanged; only the declared content type moves.
            return model_json_response(subject_dataset_response_obj), 200

        except ValidationError:
            raise
        except Exception:
            # Issue #83: log server-side; a stable message keeps exception text out of the body.
            current_app.logger.exception('Error assembling subject datasets')
            return error_jsonify('Unable to assemble subject datasets', 500)


@api_bp.route('/<type>/subject_genotype/<species>/<subject>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_sample_genotype(type, species, subject):
    species = common_lookup(species)

    if not species:
        return error_jsonify("species not found", 400)

    if type not in ['genomic', 'airrseq']:
        return error_jsonify("dataset type not valid", 400)

    try:
        # The two dataset types name their genotype clients the same way; ``type`` is
        # validated above, so the selection below always resolves.
        genotype_client = genomic.GenotypeApi if type == "genomic" else vdjbase.GenotypeApi
        genotype_response = genotype_client(Resource).get(species, subject)

        if not genotype_response or not genotype_response[0]:
            return error_jsonify("Subject not found", 400)

        genotype_set = GenotypeSet(**genotype_response[0]['GenotypeSet'])
        # Issue #126: the document bytes are unchanged; only the declared content type moves.
        return model_json_response(genotype_set), 200

    except ValidationError:
        raise
    except Exception:
        # Issue #115: log server-side; a stable message keeps exception text out of the body.
        current_app.logger.exception('Error reading the genotype')
        return error_jsonify('Unable to read genotype', 500)


@api_bp.route('/<type>/all_subjects_genotype/<species>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_all_subjects_genotype(type, species):
    species = common_lookup(species)

    if not species:
        return error_jsonify("species not found", 400)

    if type not in ['genomic', 'airrseq']:
        return error_jsonify("invalid dataset type", 400)

    try:
        # The two dataset types name their all-subjects clients the same way; ``type`` is
        # validated above, so the selection below always resolves.
        genotype_client = genomic.AllSubjectsGenotypeApi if type == "genomic" else vdjbase.AllSubjectsGenotypeApi
        genotype_response = genotype_client(Resource).get(species)

        if not genotype_response or not genotype_response[0]:
            return error_jsonify("Subject not found", 400)

        genotype_list = [GenotypeClassListItem(subject_name=s['subject_name'], genotypeSet=s['GenotypeSet'])
                         for s in genotype_response[0]]

        # Issue #126: the document bytes are unchanged; only the declared content type moves.
        return model_json_response(AllSubjectsGenotypeResponse(genotype_class_list=genotype_list)), 200

    except ValidationError:
        raise
    except Exception:
        # Issue #115: log server-side; a stable message keeps exception text out of the body.
        current_app.logger.exception('Error listing subject genotypes')
        return error_jsonify('Unable to list subject genotypes', 500)


@api_bp.route('/<type>/sample_metadata/<species>/<dataset>/<sample>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_sample_metadata(type, species, dataset, sample):
    """Get metadata for a specific sample."""
    species = common_lookup(species)

    if not species:
        return error_jsonify("species not found", 400)

    if type not in ['genomic', 'airrseq']:
        # Issue #116: rejected client input is a client error (#47 approved 400), not a server error.
        return error_jsonify("dataset type not valid", 400)

    # The two dataset types name their single-sample clients differently; on the genomic side it
    # is SubjectInfoApi, which returns one sample row per request (issue #80).
    api_class = genomic.SubjectInfoApi if type == "genomic" else vdjbase.SampleInfoApi

    try:
        sample_info = api_class(Resource).get(species, dataset, sample)
        if not sample_info or not sample_info[0]:
            return error_jsonify("Sample not found", 400)

        rep_obj = SampleMetadataResponse(Repertoire=create_repertoire_obj(sample_info[0]))
        return custom_jsonify(rep_obj.model_dump(by_alias=True)), 200

    except ValidationError:
        raise
    except BadRequest:
        # The genomic select raises rather than returning None when the species/dataset
        # pair or the sample name is unknown. That is "no such sample" for this route,
        # which the airrseq branch already answers with a 400.
        return error_jsonify("Sample not found", 400)
    except Exception:
        current_app.logger.exception('Error assembling sample metadata')
        return error_jsonify('Unable to assemble sample metadata', 500)


@api_bp.route('/<type>/all_samples_metadata/<species>/<dataset>', methods=['GET'])
@digby_protected()
@handle_model_validation_errors
def get_all_samples_metadata(type, species, dataset):
    """Get metadata all samples in a dataset."""
    species = common_lookup(species)

    if not species:
        return error_jsonify("species not found", 400)

    if type not in ['genomic', 'airrseq']:
        # Issue #116: rejected client input is a client error (#47 approved 400), not a server error.
        return error_jsonify("dataset type not valid", 400)

    api_class = genomic.AllSamplesInfoApi if type == "genomic" else vdjbase.AllSamplesInfoApi

    try:
        sample_info = api_class(Resource).get(species, dataset)
        if not sample_info or not sample_info[0]:
            return error_jsonify("Sample not found", 400)

        repertoires = [create_repertoire_obj(s) for s in sample_info[0]]
        rep_obj = AllSamplesMetadataResponse(Repertoire=repertoires)
        # Issue #84: response construction is guarded like assembly and the client
        # call, so an encoder failure is answered with the stable envelope instead
        # of escaping the view. The single-sample route guards its serialization
        # this way too; keep both routes identical. ValidationError still re-raises
        # above, so handle_model_validation_errors keeps owning validation failures.
        return custom_jsonify(rep_obj.model_dump(by_alias=True)), 200
    except ValidationError:
        raise
    except Exception:
        current_app.logger.exception('Error assembling samples metadata')
        return error_jsonify('Unable to assemble samples metadata', 500)


def create_repertoire_obj(subject_info):
    """Create a Repertoire object from subject information."""
    subject_info = substitute_defaults_for_falsy_values(Repertoire, subject_info)

    repertoire_id = f"{subject_info['patient_name']}_{subject_info['study_id']}_{subject_info['pcr_target_locus']}"
    if subject_info['repertoire_id']:
        repertoire_id += '_' + subject_info['repertoire_id']

    rep_object = Repertoire(repertoire_id=repertoire_id,
                            repertoire_name=subject_info["repertoire_name"],
                            repertoire_description=subject_info["repertoire_description"],
                            study=create_study_object(subject_info),
                            subject=create_subject_objects(subject_info),
                            sample=create_sample_processing_list(subject_info),
                            data_processing=create_data_processing_list(subject_info))
    return rep_object


def create_data_processing_list(subject_info):
    """Create a list of DataProcessing objects from subject information."""
    subject_info = substitute_defaults_for_falsy_values(DataProcessing, subject_info)

    data_processing_list = []
    data_processing_obj = DataProcessing(
        data_processing_id=subject_info["data_processing_id"],
        # primary_annotation is not required but is not nullable ... feels like a bug in the schema
        primary_annotation=subject_info["primary_annotation"] if subject_info["primary_annotation"] else False,
        software_versions=subject_info["software_versions"],
        paired_reads_assembly=subject_info["paired_reads_assembly"],
        quality_thresholds=subject_info["quality_thresholds"],
        primer_match_cutoffs=subject_info["primer_match_cutoffs"],
        collapsing_method=subject_info["collapsing_method"],
        data_processing_protocols=subject_info["data_processing_protocols"],
        data_processing_files=[subject_info["data_processing_files"]]
        if subject_info["data_processing_files"] else None,
        germline_database=subject_info["germline_database"],
        germline_set_ref=subject_info["germline_set_ref"],
        analysis_provenance_id=subject_info["analysis_provenance_id"])

    data_processing_list.append(data_processing_obj)
    return data_processing_list


def create_sample_processing_list(subject_info):
    """Create a list of SampleProcessing objects from subject information."""
    subject_info = substitute_defaults_for_falsy_values(Sample, subject_info)
    subject_info = substitute_defaults_for_falsy_values(CellProcessing, subject_info)
    subject_info = substitute_defaults_for_falsy_values(NucleicAcidProcessing, subject_info)
    subject_info = substitute_defaults_for_falsy_values(SequencingRun, subject_info)

    try:
        library_generation_method = LibraryGenerationMethod(subject_info["library_generation_method"])
    except Exception:
        library_generation_method = LibraryGenerationMethod("other")

    sample_processing_list = []
    sample_processing_obj = SampleProcessing(
        sample_processing_id=subject_info["sample_processing_id"],
        sample_id=subject_info["sample_id"],
        sample_type=subject_info["sample_type"],
        tissue=Ontology(id=subject_info["tissue_id"], label=subject_info["tissue_label"]),
        anatomic_site=subject_info["anatomic_site"],
        disease_state_sample=subject_info["disease_state_sample"],
        collection_time_point_relative=float(subject_info["collection_time_point_relative"])
        if subject_info["collection_time_point_relative"] else 0,
        collection_time_point_relative_unit=Ontology(id=subject_info["collection_time_point_relative_unit_id"],
                                                     label=subject_info["collection_time_point_relative_unit_label"]),
        collection_time_point_reference=subject_info["collection_time_point_reference"],
        biomaterial_provider=subject_info["biomaterial_provider"],
        tissue_processing=subject_info["tissue_processing"],
        cell_subset=Ontology(id=subject_info["cell_subset_id"], lable=subject_info["cell_subset_label"]),
        cell_phenotype=subject_info["cell_phenotype"],
        cell_species=Ontology(id=subject_info["cell_species_id"], lable=subject_info["cell_species_label"]),
        single_cell=str_to_bool((subject_info["single_cell"])),
        cell_number=subject_info["cell_number"] if subject_info["cell_number"] else 0,
        cells_per_reaction=subject_info["cells_per_reaction"] if subject_info["cells_per_reaction"] else 0,
        cell_storage=str_to_bool(subject_info["cell_storage"]),
        cell_quality=subject_info["cell_quality"],
        cell_isolation=subject_info["cell_isolation"],
        cell_processing_protocol=subject_info["cell_processing_protocol"],
        template_class=TemplateClass(subject_info["template_class"].upper()),
        template_quality=subject_info["template_quality"],
        template_amount=float(subject_info["template_amount"]) if subject_info["template_amount"] else 0,
        template_amount_unit=Ontology(id=subject_info["template_amount_unit_id"],
                                      label=subject_info["template_amount_unit_label"]),
        library_generation_method=library_generation_method,
        library_generation_protocol=subject_info["library_generation_protocol"],
        library_generation_kit_version=subject_info["library_generation_kit_version"],
        pcr_target=build_pcr_target(subject_info),
        complete_sequences=create_complete_sequences_enum(subject_info),
        physical_linkage=PhysicalLinkage(subject_info["physical_linkage"]),
        sequencing_run_id=subject_info["sequencing_run_id"],
        total_reads_passing_qc_filter=subject_info["total_reads_passing_qc_filter"],
        sequencing_platform=subject_info["sequencing_platform"],
        sequencing_facility=subject_info["sequencing_facility"],
        sequencing_run_date=create_date(subject_info, "sequencing_run_date"),
        sequencing_kit=subject_info["sequencing_kit"],
        sequencing_files=create_sequencing_data_object(subject_info))

    sample_processing_list.append(sample_processing_obj)

    return sample_processing_list


def build_pcr_target(subject_info):
    targets = []
    for locus in subject_info['pcr_target_locus'].split(','):
        if locus.strip().upper() in ['IGH', 'IGK', 'IGL', 'TRA', 'TRB', 'TRG', 'TRD']:
            targets.append(
                PCRTarget(pcr_target_locus=locus.strip().upper(),
                          forward_pcr_primer_target_location=subject_info['forward_pcr_primer_target_location'],
                          reverse_pcr_primer_target_location=subject_info['reverse_pcr_primer_target_location']))
    if not targets:
        targets = [
            PCRTarget(pcr_target_locus=None,
                      forward_pcr_primer_target_location=subject_info['forward_pcr_primer_target_location'],
                      reverse_pcr_primer_target_location=subject_info['reverse_pcr_primer_target_location'])
        ]
    return targets


def create_complete_sequences_enum(subject_info):
    """Create a CompleteSequences enum from subject information."""
    try:
        return CompleteSequences(subject_info["complete_sequences"])
    except Exception:
        return CompleteSequences("partial")


def create_sequencing_data_object(subject_info):
    """Create a SequencingData object from subject information."""
    subject_info = substitute_defaults_for_falsy_values(SequencingData, subject_info)

    sequencing_data_obj = SequencingData(
        sequencing_data_id=None,
        file_type=FileTypeEnum(subject_info["file_type"]) if subject_info["file_type"] else None,
        filename=subject_info["filename"],
        read_direction=ReadDirectionEnum(subject_info["read_direction"]) if subject_info["read_direction"] else None,
        read_length=int(subject_info["read_length"]) if subject_info["read_length"] else None,
        paired_filename=subject_info["paired_filename"],
        paired_read_direction=PairedReadDirectionEnum(subject_info["paired_read_direction"])
        if subject_info["paired_read_direction"] else None,
        paired_read_length=int(subject_info["paired_read_length"]) if subject_info["paired_read_length"] else None,
        index_filename=None,
        index_length=None,
    )

    return sequencing_data_obj


def str_to_bool(value):
    """Convert a string to a boolean."""
    if isinstance(value, str):
        return value.lower() == 'true'
    return bool(value)


def create_subject_objects(subject_info):
    """Create Subject objects from subject information."""
    subject_info = substitute_defaults_for_falsy_values(Subject, subject_info)

    subject_object = Subject(subject_id=subject_info["subject_id"],
                             synthetic=subject_info["synthetic"],
                             species=Ontology(id=subject_info["species_id"], label=subject_info["species_label"]),
                             organism=Ontology(id=subject_info["organism_id"], label=subject_info["organism_label"]),
                             sex=create_Sex_Enum(subject_info),
                             age_min=subject_info["age_min"],
                             age_max=subject_info["age_max"],
                             age_unit=Ontology(id=subject_info["age_unit_id"], label=subject_info["age_unit_label"]),
                             age_event=subject_info["age_event"],
                             age=subject_info["age"],
                             ancestry_population=subject_info["ancestry_population"],
                             ethnicity=subject_info["ethnicity"],
                             race=subject_info["race"],
                             strain_name=subject_info["strain_name"],
                             linked_subjects=subject_info["linked_subjects"],
                             link_type=subject_info["link_type"],
                             diagnosis=create_diagnosis_list(subject_info),
                             genotype=create_subject_genotype_obj(subject_info))

    return subject_object


def create_Sex_Enum(subject_info):
    """Create a Sex enum from subject information."""
    try:
        return SexEnum(subject_info["sex"])
    except Exception:
        return None


def create_subject_genotype_obj(subject_info):
    """Create a SubjectGenotype object from subject information."""
    subject_genotype_obj = SubjectGenotype(
        receptor_genotype_set=GenotypeSet(receptor_genotype_set_id=subject_info["receptor_genotype_set_id"]
                                          if subject_info["receptor_genotype_set_id"] is not None else "",
                                          genotype_class_list=create_genotype_model_list(subject_info)))
    return subject_genotype_obj


def create_genotype_model_list(subject_info):
    """Create a list of GenotypeModel objects from subject information."""
    # genotype_model_list = []
    # genotype_model_obj = GenotypeModel(receptor_genotype_id=)
    return None


def create_diagnosis_list(subject_info):
    """Create a list of Diagnosis objects from subject information."""
    subject_info = substitute_defaults_for_falsy_values(Diagnosis, subject_info)

    diagnosis_list = []
    diagnosis_object = Diagnosis(study_group_description=subject_info["study_group_description"],
                                 disease_diagnosis=Ontology(id=subject_info["disease_diagnosis_id"],
                                                            label=subject_info["disease_diagnosis_label"]),
                                 disease_length=subject_info["disease_length"],
                                 disease_stage=subject_info["disease_stage"],
                                 prior_therapies=subject_info["prior_therapies"],
                                 immunogen=subject_info["immunogen"],
                                 intervention=subject_info["intervention"],
                                 medical_history=subject_info["medical_history"])
    diagnosis_list.append(diagnosis_object)
    return diagnosis_list


def create_study_object(subject_info):
    """Create a Study object from subject information."""
    subject_info = substitute_defaults_for_falsy_values(Study, subject_info)

    study_object = Study(
        study_id=subject_info["study_id"],
        study_title=subject_info["study_title"],
        study_type=Ontology(id=subject_info["study_type_id"], label=subject_info["study_type_label"]),
        study_description=subject_info["study_description"],
        inclusion_exclusion_criteria=subject_info["inclusion_exclusion_criteria"],
        grants=subject_info["grants"],
        study_contact=subject_info["study_contact"],
        collected_by=subject_info["collected_by"],
        lab_name=subject_info["lab_name"],
        lab_address=subject_info["lab_address"],
        submitted_by=subject_info["submitted_by"],
        pub_ids=subject_info["pub_ids"],
        keywords_study=create_keyword_study_list(subject_info),
        adc_publish_date=create_date(subject_info, "adc_publish_date"),
        adc_update_date=create_date(subject_info, "adc_update_date"),
    )
    return study_object


def create_keyword_study_list(subject_info):
    """Create a list of KeywordsStudyEnum from subject information."""
    return [KeywordsStudyEnum('contains_ig')]


def is_required(field_info: FieldInfo) -> bool:
    """Check whether a pydantic field has to be supplied by the caller.

    Args:
        field_info: A ``FieldInfo`` from a model's ``model_fields``; required fields are
        exactly those that carry no default.

    Returns:
        True when the field is required, as reported by the field's own repr.
    """
    return 'required=True' in str(field_info)


def create_date(subject_info, field):
    """Return a naive source timestamp as text, or None when it cannot be parsed."""
    value = subject_info[field]
    if not value:
        return None

    try:
        parsed = dateutil.parser.parse(value)
    except (ValueError, TypeError):
        return None

    # The models these values land on hold naive datetimes, so a timezone has to go: an
    # offset-bearing column would otherwise be rejected at validation instead of being
    # accepted. Values carrying no timezone pass through unchanged, keeping whatever
    # precision the source had; fraction and offset are both dropped for those that do.
    if parsed.tzinfo is not None:
        naive = parsed.replace(tzinfo=None, microsecond=0)

        # Keep the source separator so a space-separated timestamp stays space separated.
        # The ISO 'T' is matched only after a date -- a bare 'T' would also match the one
        # in a zone name such as 'UTC'.
        separator = 'T' if re.search(r'\d{4}-\d{2}-\d{2}[Tt]', value) else ' '

        return naive.isoformat(sep=separator)

    return value.split('.')[0] if '.' in value else value


def get_default_value(field_type: Any) -> Any:
    """Return the substitute used for an empty source value, if this type has one.

    Args:
        field_type: The resolved annotation of the field; None when unknown.

    Returns:
        The default value, or None when nothing can be offered safely.
    """
    # The caller passes a resolved annotation, which pydantic hands back as a real type.
    # Anything that is not a plain type offers no substitute -- ``Optional[...]``,
    # ``List[...]`` and model types included -- so an empty column keeps its value unless
    # it can be defaulted safely.
    if get_origin(field_type) is not None:
        return None

    if isinstance(field_type, type):
        if issubclass(field_type, Enum):
            # Use the first value of the Enum; an empty enum offers no default either.
            return next(iter(field_type), None).value
        return PRIMITIVE_DEFAULTS.get(field_type)

    return None


def substitute_defaults_for_falsy_values(model_cls: BaseModel, data: dict) -> dict:
    """Replace present falsy required-field values with type-appropriate defaults.

    This is a default-substitution step for source rows, not validation. Keys absent
    from ``data`` are never added, so a field the metadata table does not supply stays
    missing. Among keys that are present and belong to a required field, a value of
    ``None`` or an empty non-string value is replaced by the default
    :func:`get_default_value` offers for its type; anything else is left untouched.

    Args:
        model_cls: The Pydantic model class.
        data: The data dictionary.

    Returns:
        A copy of ``data`` with falsy required-field values substituted.
    """
    filled_data = data.copy()

    for field_name, field_info in model_cls.model_fields.items():
        if field_name not in data or not is_required(field_info):
            continue

        # ``field_info.annotation`` is already resolved. A class-level __annotations__
        # mapping can be sparse for models declared under deferred annotations, which is
        # what made the previous lookup a KeyError on them.
        value = data[field_name]
        if value is None or value == '':
            default_value = get_default_value(field_info.annotation)
            if default_value is not None:
                filled_data[field_name] = default_value

    return filled_data
