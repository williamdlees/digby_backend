"""API v1 metadata assembly for sample metadata endpoints.

These suites cover the "successful API v1 metadata assembly" ticket of the Python
3.14 regression buildout: nested metadata construction and serialization through
public requests, alongside validation failures that keep their intended error
response without exposing source payloads.

Two groups are separated deliberately:

* ``AssemblyTests`` calls ``api_v1.open_api`` helpers directly. Nothing here mocks
  model construction or field assembly, so each assertion is about the mapping
  rules that turn one metadata row into nested Pydantic objects.
* ``SampleMetadataEndpointTests`` makes real Flask requests through ``/api/v1``.
  Only the database access performed by ``SubjectInfoApi`` / ``SampleInfoApi`` /
  ``AllSamplesInfoApi`` is mocked, since those are external boundaries; assembly
  itself runs inside the request, including validation failures and their logging.
* ``GenomicSingleSampleRouteTests`` goes one step further for the genomic
  single-sample branch: it builds a real in-memory database, so that route runs
  the production select across Study/Patient/Sample/SeqProtocol/TissuePro/DataPro
  instead of receiving canned rows from a mock.

Expected values are derived from the rules in ``api_v1/open_api.py`` rather than
copied from whatever a run produced, so each test names the rule it pins. A behaviour
that is not an approved contract yet is pinned as *reference* behaviour and says so in
its comment. The metadata helpers now do what they document (issue #81), and the generic
handlers no longer echo exception text (issue #79); both changes are covered below.
"""

import contextlib
from datetime import datetime
import unittest
from unittest.mock import patch

from tests.support import load_app

backend = load_app()

from api.genomic import genomic as genomic_module  # noqa: E402
from api_v1 import open_api  # noqa: E402
from db.genomic_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_api_query_filters import sample_info_filters  # noqa: E402
from schema.models import DataProcessing, NucleicAcidProcessing, SampleProcessing, Subject  # noqa: E402
from tests.unit.test_vdjbase_genotype_computation import GenomicDatabase  # noqa: E402


def metadata_row(**overrides):
    """Build one metadata row as ``get_sample_info`` would return it.

    Keys come from the real select list so a missing key cannot stand in for a
    deliberately empty value. Baseline values describe an ordinary well formed
    sample; overrides replace individual fields for invalid or boundary cases.
    """
    row = {key: None for key in sample_info_filters}
    row.update({
        'sample_name': 'Subject_IGH_01',
        'dataset': 'IGH',
        'study_id': 'STUDY001',
        'patient_name': 'Subject1',
        'subject_id': 'SUBJ001',
        'sex': 'female',
        'synthetic': True,
        'age_min': 42.0,
        'age_max': 47.0,
        'age_event': 'enrollment',
        'age_unit_id': 'UO:0000036',
        'age_unit_label': 'year',
        'species_id': 'NCBITAXON:9606',
        'species_label': 'Homo sapiens',
        'organism_id': '',
        'organism_label': '',
        'strain_name': '',
        'study_title': 'A study of IGH',
        'study_description': 'desc',
        'study_type_id': 'EFO:0009135',
        'study_type_label': 'Clinical',
        'pub_ids': 'PMID:1234567',
        'adc_publish_date': '2024-01-02T00:00:00.111',
        'adc_update_date': '2024-03-01 09:00:00',
        'disease_diagnosis_id': 'EFO:0009168',
        'disease_diagnosis_label': 'cancer',
        'data_processing_id': 'DP001',
        'primary_annotation': True,
        'software_versions': 'IgBLAST 1.6',
        'paired_reads_assembly': 'PandaSeq',
        'collapsing_method': 'MUSCLE',
        'germline_database': 'ENSEMBL build 90',
        'sample_processing_id': 'SP001',
        'sample_type': 'B-cell memory',
        'tissue_id': 'EUBRECHT:0003082',
        'tissue_label': 'spleen',
        'anatomic_site': 'spleen',
        'collection_time_point_relative': 1.5,
        'collection_time_point_relative_unit_id': 'OBI:0100049',
        'collection_time_point_relative_unit_label': 'month',
        'template_class': 'RNA',
        'template_amount': 2.5,
        'template_amount_unit_id': 'OBI:0100049',
        'template_amount_unit_label': 'ng',
        'library_generation_method': 'RT(oligo-dT)+PCR',
        'pcr_target_locus': 'IGH, IGK',
        'forward_pcr_primer_target_location': 'IGHV, +23',
        'reverse_pcr_primer_target_location': 'IGHG, +57',
        'complete_sequences': 'complete+untemplated',
        'physical_linkage': 'none',
        'sequencing_run_id': 'SRR11610494',
        'total_reads_passing_qc_filter': 12345,
        'sequencing_platform': 'Illumina NovaSeq',
        'sequencing_run_date': '2024-01-03T00:00:00.123456',
        'file_type': 'fastq',
        'filename': 'Subject_IGH_01_R1_001.fastq',
        'read_direction': 'forward',
        'read_length': 150,
        'paired_filename': None,
        'paired_read_direction': None,
        'paired_read_length': None,
        'receptor_genotype_set_id': 'GSET001',
        'repertoire_id': 'R0001',
        'repertoire_name': 'Rep name',
        'repertoire_description': 'Rep desc',
    })
    row.update(overrides)
    return row


# Source values that are present but empty rather than populated. Numeric columns
# get real numbers or null here, never an empty string: pydantic rejects '' in a
# numeric column instead of the assembly defaulting it.
EMPTY_SOURCE_VALUES = {
    'age_min': 0.0,
    'age_max': 0.0,
    'collection_time_point_relative': None,
    'template_amount': None,
    'total_reads_passing_qc_filter': None,
    'read_length': None,
    'paired_read_length': None,
    'repertoire_id': None,
    'repertoire_name': None,
    'repertoire_description': None,
    'data_processing_files': None,
    'synthetic': '',
    'primary_annotation': None,
}


class AssemblyTests(unittest.TestCase):
    """Mapping rules that turn one metadata row into nested Pydantic objects."""

    def test_repertoire_id_is_built_from_patient_study_and_locus(self):
        # repertoire_id is a composition, not an identifier copied from the source
        # column: patient, study and the whole locus string are joined by
        # underscores, and any stored id is appended after them. An empty stored id
        # contributes nothing because the join happens on truthiness.
        base = dict(patient_name='Subject1', study_id='STUDY001')

        without_id = open_api.create_repertoire_obj(metadata_row(**base, repertoire_id=None))
        self.assertEqual(without_id.repertoire_id, 'Subject1_STUDY001_IGH, IGK')

        empty_id = open_api.create_repertoire_obj(metadata_row(**base, repertoire_id=''))
        self.assertEqual(empty_id.repertoire_id, without_id.repertoire_id)

        with_id = open_api.create_repertoire_obj(metadata_row(**base, repertoire_id='R7'))
        self.assertEqual(with_id.repertoire_id, 'Subject1_STUDY001_IGH, IGK_R7')

    def test_populated_row_produces_the_expected_document_shape(self):
        repertoire = open_api.create_repertoire_obj(metadata_row())
        document = repertoire.model_dump(by_alias=True)

        self.assertEqual(sorted(document), ['data_processing', 'repertoire_description',
                                            'repertoire_id', 'repertoire_name', 'sample',
                                            'study', 'subject'])
        self.assertEqual(len(document['sample']), 1)
        self.assertEqual(len(document['data_processing']), 1)
        self.assertEqual(len(document['subject']['diagnosis']), 1)

    def test_ontology_pairs_come_from_source_id_and_label_columns(self):
        repertoire = open_api.create_repertoire_obj(metadata_row())
        sample = repertoire.sample[0]
        diagnosis = repertoire.subject.diagnosis[0]

        self.assertEqual((repertoire.study.study_type.id, repertoire.study.study_type.label),
                         ('EFO:0009135', 'Clinical'))
        self.assertEqual((sample.tissue.id, sample.tissue.label),
                         ('EUBRECHT:0003082', 'spleen'))
        # Labels are copied verbatim, so an absent label is null while a present but
        # empty one stays an empty string.
        self.assertEqual((sample.cell_subset.id, sample.cell_subset.label), (None, None))
        self.assertEqual((diagnosis.disease_diagnosis.id, diagnosis.disease_diagnosis.label),
                         ('EFO:0009168', 'cancer'))
        self.assertEqual((repertoire.subject.species.id, repertoire.subject.species.label),
                         ('NCBITAXON:9606', 'Homo sapiens'))

    def test_empty_source_values_produce_defaults_not_nulls(self):
        sparse = open_api.create_repertoire_obj(metadata_row(**EMPTY_SOURCE_VALUES))
        sample = sparse.sample[0]

        self.assertEqual(sample.template_amount, 0.0)
        self.assertEqual(sample.cell_number, 0)
        self.assertEqual(sample.cells_per_reaction, 0)
        self.assertIs(sparse.subject.synthetic, False)
        self.assertIs(sparse.data_processing[0].primary_annotation, False)
        self.assertIs(sample.single_cell, False)
        self.assertIs(sample.cell_storage, False)

    def test_enum_sources_fall_back_when_the_value_is_invalid(self):
        repertoire = open_api.create_repertoire_obj(metadata_row(
            library_generation_method='not a method', complete_sequences='almost'))
        sample = repertoire.sample[0]
        self.assertEqual(sample.library_generation_method.value, 'other')
        self.assertEqual(sample.complete_sequences.value, 'partial')

        # An unreadable sex is not coerced to a guess.
        repertoire = open_api.create_repertoire_obj(metadata_row(sex='neither'))
        self.assertIsNone(repertoire.subject.sex)

    def test_enum_sources_without_a_guard_raise(self):
        # template_class and the sequencing enums are handed straight to their
        # constructors, so an invalid source value is an error rather than a silent
        # fallback -- the opposite of the cases above. Pinning that keeps it visible.
        for field, value in (('file_type', 'csv'), ('read_direction', 'sideways')):
            with self.subTest(field=field, value=value):
                with self.assertRaises(ValueError):
                    open_api.create_repertoire_obj(metadata_row(**{field: value}))

    def test_pcr_target_splits_loci_and_keeps_primer_locations_per_entry(self):
        sample = open_api.create_repertoire_obj(metadata_row()).sample[0]
        targets = [t.model_dump() for t in sample.pcr_target]

        self.assertEqual([t['pcr_target_locus'] for t in targets], ['IGH', 'IGK'])
        self.assertEqual({t['forward_pcr_primer_target_location'] for t in targets},
                         {'IGHV, +23'})
        self.assertEqual(len(targets[0]), 3)

    def test_unrecognized_loci_collapse_to_a_single_entry(self):
        # Only loci in the enum survive the comma split; anything else leaves one
        # target with no locus rather than dropping the sample's PCR data.
        for locus in ('FOXP1', ''):
            sample = open_api.create_repertoire_obj(metadata_row(pcr_target_locus=locus)).sample[0]
            targets = [t.model_dump() for t in sample.pcr_target]
            self.assertEqual([t['pcr_target_locus'] for t in targets], [None])

        # A null locus column is not a supported shape: the split that builds the
        # target list needs a string.
        with self.assertRaises(AttributeError):
            open_api.create_repertoire_obj(metadata_row(pcr_target_locus=None))

    def test_create_date_strips_fractional_seconds(self):
        # Fractional seconds are dropped; the rest of the timestamp is kept.
        cases = (('2024-01-03T00:00:00.123456', '2024-01-03T00:00:00'),
                 ('2024-01-03 09:00:00', '2024-01-03 09:00:00'))
        for value, expected in cases:
            with self.subTest(value=value):
                self.assertEqual(open_api.create_date({'d': value}, 'd'), expected)

    def test_create_date_returns_none_for_unparsable_values(self):
        for value in ('', None, 'not-a-date'):
            with self.subTest(value=value):
                self.assertIsNone(open_api.create_date({'d': value}, 'd'))

    def test_create_date_strips_timezone_offsets(self):
        # Issue #81: the function promises that a timezone is removed. Offsets are dropped
        # in ISO 8601 extended and basic form, with or without seconds, plus the 'Z'
        # designator -- all of them reach models whose date fields reject aware values.
        cases = (('2024-01-02T00:00:00+02:00', '2024-01-02T00:00:00'),
                 ('2024-01-02T00:00:00-0530', '2024-01-02T00:00:00'),
                 ('2024-01-02T00:00:00Z', '2024-01-02T00:00:00'),
                 ('2024-01-03 09:00:00+02:00', '2024-01-03 09:00:00'))
        for value, expected in cases:
            with self.subTest(value=value):
                self.assertEqual(open_api.create_date({'d': value}, 'd'), expected)

    def test_create_date_strips_timezone_forms_without_seconds(self):
        # A hours-only offset and a named zone are both recognized as timezones, so they
        # cannot slip through to the model either. The output keeps seconds because the
        # date fields need them, while microseconds are dropped as for plain fractions.
        cases = (('2024-01-02T00:00:00+02', '2024-01-02T00:00:00'),
                 ('2024-01-03T09:00:00.5+02:00', '2024-01-03T09:00:00'))
        for value, expected in cases:
            with self.subTest(value=value):
                self.assertEqual(open_api.create_date({'d': value}, 'd'), expected)

    def test_create_date_keeps_the_source_separator_for_a_named_zone(self):
        # A space-separated source stays space separated. Matching a bare 'T' for the
        # ISO delimiter would also pick up the T in 'UTC', which turns this into 'T'
        # separated output and breaks that expectation.
        self.assertEqual(open_api.create_date({'d': '2024-01-02 09:00 UTC'}, 'd'),
                         '2024-01-02 09:00:00')
        self.assertEqual(open_api.create_date({'d': '2024-01-02T09:00:00Z'}, 'd'),
                         '2024-01-02T09:00:00')

    def test_substitute_defaults_for_falsy_values_only_substitutes_present_falsy_values(self):
        # Issue #81: despite the original docstring, absent required fields are never
        # added; only values that are present and falsy can be replaced.
        self.assertEqual(open_api.substitute_defaults_for_falsy_values(Subject, {}), {})

        filled = open_api.substitute_defaults_for_falsy_values(
            NucleicAcidProcessing, {'library_generation_method': '', 'complete_sequences': ''})
        self.assertEqual(filled['library_generation_method'], 'PCR')
        self.assertEqual(filled['complete_sequences'], 'partial')

        # Only the first value of the enum is offered, so a row that leaves an enum
        # column empty silently becomes that value before validation.
        filled = open_api.substitute_defaults_for_falsy_values(
            NucleicAcidProcessing, {'template_class': '', 'physical_linkage': ''})
        self.assertEqual(filled['template_class'], 'DNA')
        self.assertEqual(filled['physical_linkage'], 'none')

        filled = open_api.substitute_defaults_for_falsy_values(
            Subject, {'synthetic': '', 'subject_id': ''})
        self.assertIs(filled['synthetic'], False)
        self.assertEqual(filled['subject_id'], '')

        # A non-empty value is left alone even when the field is required, and an
        # optional annotation never resolves to a substitute.
        filled = open_api.substitute_defaults_for_falsy_values(
            DataProcessing, {'software_versions': 'IgBLAST 1.6', 'germline_database': ''})
        self.assertEqual(filled['software_versions'], 'IgBLAST 1.6')
        self.assertEqual(filled['germline_database'], '')

        # Types come from model_fields rather than __annotations__: models declared under
        # `from __future__ import annotations` keep those mappings sparse (SampleProcessing
        # has 38 fields and a single annotation entry), which made any present required
        # field a KeyError on this path. An annotated generic still offers no substitute,
        # so substitution stays limited to plain enum and primitive columns.
        self.assertEqual(
            open_api.substitute_defaults_for_falsy_values(
                SampleProcessing, {'template_class': '', 'collection_time_point_relative': None}),
            {'template_class': 'DNA', 'collection_time_point_relative': None})

    def test_str_to_bool_only_matches_the_string_true(self):
        self.assertIs(open_api.str_to_bool('true'), True)
        self.assertIs(open_api.str_to_bool('TRUE'), True)
        self.assertIs(open_api.str_to_bool('False'), False)
        self.assertIs(open_api.str_to_bool('yes'), False)


class SampleMetadataEndpointTests(unittest.TestCase):

    def setUp(self):
        self.client = backend.app.test_client()
        config = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config.start()
        self.addCleanup(config.stop)

    def request_sample_metadata(self, row, type='airrseq', api_class=open_api.vdjbase.SampleInfoApi):
        """Send one single-sample metadata request with only the DB access mocked."""
        patches = [patch.object(open_api, 'common_lookup', return_value='Example'),
                   patch.object(api_class, 'get', return_value=(row, 200))]

        with contextlib.ExitStack() as stack:
            for patcher in patches:
                stack.enter_context(patcher)
            return self.client.get(
                f'/api/v1/{type}/sample_metadata/Example/IGH/{row["sample_name"]}')

    def test_successful_request_serializes_the_assembled_document(self):
        response = self.request_sample_metadata(metadata_row())

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.mimetype, 'application/json')
        payload = response.get_json(force=True)
        self.assertEqual(list(payload), ['Repertoire'])
        repertoire = payload['Repertoire']

        self.assertEqual(repertoire['repertoire_id'], 'Subject1_STUDY001_IGH, IGK_R0001')
        self.assertEqual(repertoire['study']['keywords_study'], ['contains_ig'])
        # A microsecond source value keeps whole seconds; a space-separated one is
        # passed through unchanged.
        self.assertEqual(repertoire['study']['adc_publish_date'], '2024-01-02T00:00:00')
        # create_date hands a space-separated timestamp through unchanged, and the
        # model re-serializes it as ISO when the response is built.
        self.assertEqual(repertoire['study']['adc_update_date'], '2024-03-01T09:00:00')
        self.assertEqual(repertoire['sample'][0]['sequencing_run_date'], '2024-01-03')
        self.assertEqual([t['pcr_target_locus'] for t in repertoire['sample'][0]['pcr_target']],
                         ['IGH', 'IGK'])
        # Genotype assembly is not implemented here, so the allele list stays null
        # rather than claiming that no alleles were found.
        self.assertEqual(repertoire['subject']['genotype']['receptor_genotype_set'],
                         {'receptor_genotype_set_id': 'GSET001', 'genotype_class_list': None})

    def test_absent_source_values_still_assemble_with_defaults(self):
        response = self.request_sample_metadata(metadata_row(**EMPTY_SOURCE_VALUES))

        self.assertEqual(response.status_code, 200)
        repertoire = response.get_json(force=True)['Repertoire']
        sample = repertoire['sample'][0]

        self.assertIsNone(repertoire['repertoire_name'])
        self.assertIsNone(sample['biomaterial_provider'])
        self.assertIsNone(sample['library_generation_protocol'])
        self.assertEqual(sample['template_amount'], 0.0)
        self.assertIs(repertoire['data_processing'][0]['primary_annotation'], False)

    def test_both_dataset_types_build_the_same_document(self):
        # All-samples requests for both dataset types run the same assembly helpers;
        # only the client they reach for differs, so identical rows must produce
        # identical documents under the shared 'Repertoire' alias key.
        # Two patients, so the assertion also shows that repertoire_id is keyed off
        # patient_name rather than sample_name.
        rows = [metadata_row(patient_name='SubjectA'),
                metadata_row(patient_name='SubjectB', sample_name='SubjectB_Sample')]
        payloads = []
        for dataset_type, module in (('genomic', open_api.genomic), ('airrseq', open_api.vdjbase)):
            with contextlib.ExitStack() as stack:
                stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
                stack.enter_context(
                    patch.object(module.AllSamplesInfoApi, 'get', return_value=(rows, 200)))
                response = self.client.get(
                    f'/api/v1/{dataset_type}/all_samples_metadata/Example/IGH')

            self.assertEqual(response.status_code, 200)
            payloads.append(response.get_json(force=True)['Repertoire'])

        self.assertEqual(payloads[0], payloads[1])
        self.assertEqual([p['repertoire_id'] for p in payloads[0]],
                         ['SubjectA_STUDY001_IGH, IGK_R0001',
                          'SubjectB_STUDY001_IGH, IGK_R0001'])

    def test_invalid_dataset_type_is_rejected(self):
        # Issue #116: an unsupported dataset type is rejected client input, so both routes
        # answer 400 with the message the dataset-type checks elsewhere in API v1 use.
        # These branches used to answer 500 with 'invalid dataset type' (single-sample)
        # and 'No such type' (all-samples). The full 400-vs-500 contract for these routes
        # is pinned by tests/unit/test_open_api_input_status_codes.py.
        with patch.object(open_api, 'common_lookup', return_value='Example'):
            single = self.client.get('/api/v1/metagenomics/sample_metadata/Example/IGH/S1')
            all_samples = self.client.get('/api/v1/metagenomics/all_samples_metadata/Example/IGH')

        self.assertEqual(single.status_code, 400)
        self.assertEqual(single.get_json(force=True)['message'], 'dataset type not valid')
        self.assertEqual(all_samples.status_code, 400)
        self.assertEqual(all_samples.get_json(force=True)['message'], 'dataset type not valid')

    def test_genomic_single_sample_route_builds_the_same_document_as_airrseq(self):
        # Issue #80: the genomic single-sample branch now reaches for the client that
        # actually exists on its side of the API (``SubjectInfoApi``). Both branches run
        # the same assembly helpers, so one metadata row must produce one document.
        airrseq = self.request_sample_metadata(metadata_row(), type='airrseq')
        genomic_response = self.request_sample_metadata(
            metadata_row(), type='genomic', api_class=open_api.genomic.SubjectInfoApi)

        self.assertEqual(genomic_response.status_code, 200)
        self.assertEqual(genomic_response.get_json(force=True)['Repertoire'],
                         airrseq.get_json(force=True)['Repertoire'])

    def test_validation_failure_returns_500_without_the_offending_value(self):
        # A value the model cannot coerce reaches assembly unaltered. The error
        # response names the field and the reason, but not the source value behind it.
        with patch.object(backend.app.logger, 'error') as log:
            response = self.request_sample_metadata(metadata_row(cell_number='abc'))

        self.assertEqual(response.status_code, 500)
        message = response.get_json(force=True)['message']
        self.assertEqual(message, 'Invalid response data: cell_number: '
                         'Input should be a valid integer, unable to parse string as an integer')
        self.assertNotIn('abc', response.get_data(as_text=True))

        log.assert_called_once_with('%s: %s', 'SampleProcessing', message)

    def test_timezone_aware_source_date_is_normalized(self):
        # Issue #81: an offset-bearing column used to reach the model intact and be
        # rejected with a validation error. The offset is now stripped during assembly,
        # so the row is accepted and the naive timestamp is what gets serialized.
        with patch.object(backend.app.logger, 'error') as log:
            response = self.request_sample_metadata(
                metadata_row(adc_publish_date='2024-01-02T00:00:00+02:00'))

        self.assertEqual(response.status_code, 200)
        repertoire = response.get_json(force=True)['Repertoire']
        self.assertEqual(repertoire['study']['adc_publish_date'], '2024-01-02T00:00:00')
        log.assert_not_called()

    def test_missing_sample_returns_400(self):
        for source in (None, [], {}):
            with self.subTest(source=source):
                with contextlib.ExitStack() as stack:
                    stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
                    stack.enter_context(patch.object(
                        open_api.vdjbase.SampleInfoApi, 'get', return_value=(source, 200)))
                    response = self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/S1')
                self.assertEqual(response.status_code, 400)
                self.assertEqual(response.get_json(force=True)['message'], 'Sample not found')

    def test_unexpected_failure_answers_500_as_an_error_response(self):
        # Issue #79 fix: a failure that is not validation-driven now goes through the
        # generic handler, which logs server-side and answers with a stable message.
        # This pins that pairing end to end for one route; the disclosure test below
        # exercises all four routes with source values that would otherwise leak.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(
                open_api.vdjbase.SampleInfoApi, 'get', side_effect=RuntimeError('boom')))
            response = self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/S1')

        self.assertEqual(response.status_code, 500)
        payload = response.get_json(force=True)
        self.assertEqual(list(payload), ['message'])
        self.assertNotIn('Repertoire', payload)
        self.assertEqual(payload['message'], 'Unable to assemble sample metadata')
        log.assert_called_once_with('Error assembling sample metadata')

    def test_unexpected_client_failure_is_logged_without_disclosure(self):
        # Issue #79 fix: each generic handler on both metadata routes logs the failure
        # server-side and answers with a stable message, so neither source values nor
        # internal error text reach the response body. Both dataset types are covered
        # for single-sample and all-samples, since each route pair branches on the URL's
        # dataset type and then shares one handler body.
        secret = 'abc'
        error_message = f"invalid literal for int() with base 10: '{secret}'"

        def failing_get(*args, **kwargs):
            raise ValueError(error_message)

        stable_messages = {
            '/api/v1/airrseq/sample_metadata/Example/IGH/S1': 'Unable to assemble sample metadata',
            '/api/v1/genomic/sample_metadata/Example/IGH/S1': 'Unable to assemble sample metadata',
            '/api/v1/airrseq/all_samples_metadata/Example/IGH': 'Unable to assemble samples metadata',
            '/api/v1/genomic/all_samples_metadata/Example/IGH': 'Unable to assemble samples metadata',
        }

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(open_api.vdjbase.SampleInfoApi, 'get', side_effect=failing_get))
            stack.enter_context(
                patch.object(open_api.genomic.SubjectInfoApi, 'get', side_effect=failing_get))
            stack.enter_context(patch.object(open_api.vdjbase.AllSamplesInfoApi, 'get', side_effect=failing_get))
            stack.enter_context(patch.object(open_api.genomic.AllSamplesInfoApi, 'get', side_effect=failing_get))

            for path, stable_message in stable_messages.items():
                with self.subTest(path=path):
                    response = self.client.get(path)
                    self.assertEqual(response.status_code, 500)
                    payload = response.get_json(force=True)
                    self.assertEqual(list(payload), ['message'])
                    self.assertEqual(payload['message'], stable_message)
                    self.assertNotIn(secret, response.get_data(as_text=True))

        self.assertEqual(log.call_count, len(stable_messages))

    def test_assembly_failure_after_client_call_is_logged_without_disclosure(self):
        # Issue #79 fix also guards the repertoire assembly itself, not only the
        # client call: a row that fails mid-assembly must answer with the route's
        # stable message on both metadata routes.
        secret = 'abc'
        error_message = f"invalid literal for int() with base 10: '{secret}'"

        def failing_create(subject_info):
            raise ValueError(error_message)

        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(open_api.vdjbase.SampleInfoApi, 'get',
                                             return_value=(metadata_row(), 200)))
            stack.enter_context(patch.object(open_api.vdjbase.AllSamplesInfoApi, 'get',
                                             return_value=([metadata_row()], 200)))
            stack.enter_context(patch.object(open_api, 'create_repertoire_obj', side_effect=failing_create))

            single_sample = self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/S1')
            all_samples = self.client.get('/api/v1/airrseq/all_samples_metadata/Example/IGH')

        for response, stable_message in [
                (single_sample, 'Unable to assemble sample metadata'),
                (all_samples, 'Unable to assemble samples metadata')]:
            self.assertEqual(response.status_code, 500)
            payload = response.get_json(force=True)
            self.assertEqual(list(payload), ['message'])
            self.assertEqual(payload['message'], stable_message)
            self.assertNotIn(secret, response.get_data(as_text=True))

        self.assertEqual(log.call_count, 2)

    def test_serialization_failure_stays_inside_the_guard_on_both_routes(self):
        # Issue #84: both metadata routes build their response document inside the
        # guarded block, so a failure raised by custom_jsonify() is answered with the
        # route's stable message instead of escaping the view. The single-sample route
        # has always behaved this way; pinning it for all-samples keeps the two routes'
        # contracts identical. Validation failures keep reaching
        # handle_model_validation_errors unchanged (see test_open_api_validation.py),
        # since serialization only runs on the success path.
        with contextlib.ExitStack() as stack:
            log = stack.enter_context(patch.object(backend.app.logger, 'exception'))
            stack.enter_context(patch.object(open_api, 'common_lookup', return_value='Example'))
            stack.enter_context(patch.object(open_api.vdjbase.SampleInfoApi, 'get',
                                             return_value=(metadata_row(), 200)))
            stack.enter_context(patch.object(open_api.vdjbase.AllSamplesInfoApi, 'get',
                                             return_value=([metadata_row()], 200)))
            stack.enter_context(patch.object(
                open_api, 'custom_jsonify',
                side_effect=TypeError('Object of type X is not JSON serializable')))

            single_sample = self.client.get('/api/v1/airrseq/sample_metadata/Example/IGH/S1')
            all_samples = self.client.get('/api/v1/airrseq/all_samples_metadata/Example/IGH')

        for response, stable_message in [
                (single_sample, 'Unable to assemble sample metadata'),
                (all_samples, 'Unable to assemble samples metadata')]:
            self.assertEqual(response.status_code, 500)
            payload = response.get_json(force=True)
            self.assertEqual(list(payload), ['message'])
            self.assertEqual(payload['message'], stable_message)

        self.assertEqual(log.call_count, 2)


class QuerySessionDatabase(GenomicDatabase):
    """A dataset provider matching the contract this route's select relies on.

    ``api.genomic.genomic.get_sample_info`` queries through ``db.session`` rather than
    calling ``get_session()``; the deployed content provider exposes both, so one long-lived
    session is added here to make that call a genuine run of the production query.
    """

    def __init__(self):
        super().__init__()
        self.session = self._session_factory()


class GenomicSingleSampleRouteTests(unittest.TestCase):
    """The genomic single-sample metadata route exercised against real queries.

    Issue #80: this branch is the one place where the deployed client and the assembled
    document are only known to agree in principle, so nothing about it is mocked away
    from the production select. Each case builds an in-memory database through the same
    provider stand-in tests/unit/test_vdjbase_genotype_computation.py uses, so
    ``SubjectInfoApi.get`` runs the real query across Study/Patient/Sample/SeqProtocol/
    TissuePro/DataPro and ``create_repertoire_obj`` receives whatever those joins yield.

    Only the dataset registry is mocked: a unit run has no study data on disk, and both
    ``common_lookup`` (in api_v1.open_api) and ``get_genomic_db`` (in api.genomic.genomic)
    read their own module global, so both names are pointed at one map.
    """

    def setUp(self):
        self.client = backend.app.test_client()
        config_patch = patch.dict(backend.app.config, JWT_USER='', JWT_PASSWORD='')
        config_patch.start()
        self.addCleanup(config_patch.stop)

        self.databases = {'Example': {}}
        for module in (open_api, genomic_module):
            patcher = patch.object(module, 'genomic_dbs', self.databases)
            patcher.start()
            self.addCleanup(patcher.stop)

    def tearDown(self):
        for datasets in self.databases.values():
            for database in datasets.values():
                database.engine.dispose()

    def dataset(self, sample_name='samples_GEN_01'):
        """Register one genomic dataset holding a single seeded sample."""

        database = QuerySessionDatabase()
        self.databases['Example']['IGH'] = database

        study_row = database.seed(Study(study_id='PRJNA001',
                                        study_title='A genomic IGH study',
                                        study_type_id='EFO:0009135',
                                        study_type_label='Clinical',
                                        adc_publish_date=datetime(2024, 1, 2)))
        patient_row = database.seed(Patient(patient_name='P_GEN', subject_id='SUB856413',
                                            study_id=study_row.id, synthetic=False, sex='male',
                                            species_id='NCBITAXON:9606', species_label='Homo sapiens',
                                            receptor_genotype_set_id='GSET9'))
        seq_protocol_row = database.seed(SeqProtocol(template_class='RNA',
                                                     library_generation_method='RT(oligo-dT)+PCR',
                                                     pcr_target_locus='IGH, IGK',
                                                     forward_pcr_primer_target_location='IGHV, +23',
                                                     reverse_pcr_primer_target_location='IGHG, +57',
                                                     read_length=150,
                                                     sequencing_platform='Illumina NovaSeq'))
        tissue_pro_row = database.seed(TissuePro(tissue_label='blood'))
        data_pro_row = database.seed(DataPro(data_processing_id='DP9',
                                             software_versions='IgBLAST 1.6',
                                             germline_database='ENSEMBL build 90'))

        sample_row = database.seed(Sample(id=None, sample_name=sample_name, study_id=study_row.id,
                                          patient_id=patient_row.id,
                                          seq_protocol_id=seq_protocol_row.id,
                                          tissue_pro_id=tissue_pro_row.id, data_pro_id=data_pro_row.id,
                                          sample_id='SUP52415', sample_processing_id='SP9',
                                          sample_type='B-cell memory', tissue_id='EUBRECHT:0003082',
                                          anatomic_site='spleen', sequencing_run_id='SRR11610494',
                                          total_reads_passing_qc_filter=12345,
                                          sequencing_run_date=datetime(2024, 1, 3),
                                          file_type='fastq', filename='samples_GEN_01_R1_001.fastq',
                                          read_direction='forward'))
        return sample_row

    def request(self, sample_name):
        with patch.object(open_api, 'common_lookup', return_value='Example'):
            return self.client.get(f'/api/v1/genomic/sample_metadata/Example/IGH/{sample_name}')

    def test_seeded_row_assembles_into_the_expected_document(self):
        """Every asserted value below is derived from the seeded rows, not from a run."""

        sample_row = self.dataset()
        response = self.request(sample_row.sample_name)

        self.assertEqual(response.status_code, 200)
        self.assertEqual(response.mimetype, 'application/json')
        payload = response.get_json(force=True)
        self.assertEqual(list(payload), ['Repertoire'])
        repertoire = payload['Repertoire']

        # repertoire_id is a composition of patient, study and locus; the genomic sample
        # carries no stored identifier, so nothing is appended.
        self.assertEqual(repertoire['repertoire_id'], 'P_GEN_PRJNA001_IGH, IGK')
        self.assertEqual(repertoire['study']['study_type'], {'id': 'EFO:0009135', 'label': 'Clinical'})
        # get_sample_info hands a stored date column over as an ISO date string, so no
        # fractional seconds arrive to drop; Study's datetime field serializes that date at
        # midnight when the response is built.
        self.assertEqual(repertoire['study']['adc_publish_date'], '2024-01-02T00:00:00')

        sample = repertoire['sample'][0]
        self.assertEqual([t['pcr_target_locus'] for t in sample['pcr_target']], ['IGH', 'IGK'])
        self.assertEqual({(t['forward_pcr_primer_target_location'], t['reverse_pcr_primer_target_location'])
                          for t in sample['pcr_target']}, {('IGHV, +23', 'IGHG, +57')})
        self.assertEqual(sample['sample_processing_id'], 'SP9')
        self.assertEqual(sample['sequencing_run_date'], '2024-01-03')
        self.assertEqual(sample['total_reads_passing_qc_filter'], 12345)

        # Genotype assembly is not implemented for this route, so the allele list stays
        # null rather than claiming that no alleles were found.
        self.assertEqual(repertoire['subject']['genotype']['receptor_genotype_set'],
                         {'receptor_genotype_set_id': 'GSET9', 'genotype_class_list': None})

    def test_unknown_sample_answers_400_like_the_airrseq_branch(self):
        # A genomic sample name that is not in the dataset makes get_sample_info raise
        # BadRequest, which the route must answer with the same stable message the airrseq
        # branch returns when its client reports no sample.
        self.dataset()

        response = self.request('not_a_sample')
        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.get_json(force=True)['message'], 'Sample not found')

    def test_unknown_dataset_answers_400_like_the_airrseq_branch(self):
        # The genomic select refuses a species/dataset pair that is not registered; the
        # client-side check in SubjectInfoApi is absent, so this arrives as an exception.
        self.dataset()

        with patch.object(open_api, 'common_lookup', return_value='Example'):
            response = self.client.get('/api/v1/genomic/sample_metadata/Example/NOT_A_LOCUS/samples_GEN_01')

        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.get_json(force=True)['message'], 'Sample not found')

    def test_unregistered_species_never_reaches_the_client(self):
        # The dataset type and species checks run before any client class is resolved, so
        # a species that no registered database covers cannot reach this branch at all.
        with patch.object(open_api, 'common_lookup', return_value=None):
            response = self.client.get('/api/v1/genomic/sample_metadata/Example/IGH/S1')

        self.assertEqual(response.status_code, 400)
        self.assertEqual(response.get_json(force=True)['message'], 'species not found')


if __name__ == '__main__':
    unittest.main()
