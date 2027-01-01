# Services related to vdjbase repseq-based data sets

import datetime
import decimal
import os.path
from os.path import isfile
import json
from math import ceil, isfinite
import pickle
from io import BytesIO

from flask import request, send_file
from flask_restx import Resource, reqparse

from api.reports.report_utils import make_output_file
from api.restx import api
from sqlalchemy import inspect, func, or_
from sqlalchemy.exc import ArgumentError, SQLAlchemyError
from sqlalchemy_filters import apply_filters
from sqlalchemy_filters.exceptions import BadFilterFormat, FieldNotFound
from sqlalchemy_filters.filters import Operator
from werkzeug.exceptions import BadRequest
from db.filter_list import apply_filter_to_list, preds as list_filter_operators
from api.system.system import digby_protected

from app import vdjbase_dbs, app, genomic_dbs, madc_index
from db.vdjbase_api_query_filters import sample_info_filters, sequence_filters
from db.vdjbase_model import HaplotypesFile, SamplesHaplotype, Allele, AllelesSample, Gene, AlleleConfidenceReport, HaplotypeEvidence, AlleleAliasSets
from db.vdjbase_airr_model import GenoDetection, SeqProtocol, Study, TissuePro, Patient, Sample, DataPro
from db.genomic_db import Gene as GenomicGene
from db.genomic_airr_model import Sample as GenomicSample

from api.reports.genotypes import process_repseq_genotype

VDJBASE_SAMPLE_PATH = os.path.join(app.config['STATIC_PATH'], 'study_data/VDJbase/samples')


# Return SqlAlchemy row as a dict, using correct column names
def object_as_dict(obj):
    return {c.key: getattr(obj, c.key) for c in inspect(obj).mapper.column_attrs}


ns = api.namespace('repseq', description='Genes and annotations inferred from RepSeq data')

# for use by genomic api


def get_vdjbase_species():
    return list(vdjbase_dbs.keys())


def get_genomic_species():
    return list(genomic_dbs.keys())


@ns.route('/species')
class SpeciesApi(Resource):

    @digby_protected()
    def get(self):
        """ Returns the list of species for which information is held """
        return list(set(vdjbase_dbs.keys()) | set(get_genomic_species()))


@ns.route('/vdjbases_stats')
class VdjBasesStatsApi(Resource):

    @digby_protected()
    def get(self):
        """Return total_species, annotated_repertoires and annotated_genomic_loci.

        Species are unique across both collections. Sample records are counted once
        per database, including records repeated across loci.
        """
        return {
            'total_species':
            len(set(vdjbase_dbs) | set(genomic_dbs)),
            'annotated_repertoires':
            sum(db.get_session().query(Sample.id).count() for datasets in vdjbase_dbs.values()
                for db in datasets.values()),
            'annotated_genomic_loci':
            sum(db.get_session().query(GenomicSample.id).count() for datasets in genomic_dbs.values()
                for db in datasets.values()),
        }


def find_datasets(species):
    datasets = []
    for name, v in vdjbase_dbs[species].items():
        try:
            created = v.created.strftime('%Y-%m-%d')
        except (AttributeError, TypeError, ValueError):
            created = ''
        datasets.append({'dataset': name, 'description': v.description, 'created': created})
    return datasets


@ns.route('/all_novels')
class NovelsApi(Resource):

    @digby_protected()
    def get(self):
        """ Returns the list all novel alleles across all datasets """
        ret = {}
        species = get_vdjbase_species()
        for sp in species:
            if sp in vdjbase_dbs:
                for ds_name, ds in vdjbase_dbs[sp].items():
                    session = ds.session
                    novels = session.query(Allele).filter(Allele.novel == 1).all()

                    if novels:
                        if sp not in ret:
                            ret[sp] = {}
                        if ds_name not in ret[sp]:
                            ret[sp][ds_name] = {}
                        for novel in novels:
                            ret[sp][ds_name][novel.name] = (novel.seq.replace('.', ''), novel.appears)

        return ret


@ns.route('/novels/<string:species>/<string:dataset>')
class NovelsSpApi(Resource):

    @digby_protected()
    def get(self, species, dataset):
        """ Returns details of full-length novel alleles in a single dataset"""
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        session = vdjbase_dbs[species][dataset].get_session()
        novels = session.query(Allele)\
            .join(AllelesSample)\
            .join(Sample)\
            .join(SeqProtocol, Sample.seq_protocol_id == SeqProtocol.id)\
            .filter(Allele.novel.is_(True))\
            .filter(Allele.is_single_allele.is_(True))\
            .filter(or_(SeqProtocol.complete_sequences.ilike('full'), SeqProtocol.complete_sequences.ilike('complete')))\
            .all()

        results = {}
        for novel in novels:
            result = {
                'name': novel.name,
                'subject_count': len(set([sample.patient_id for sample in novel.samples])),
                'j_haplotypes': 0,
                'd_haplotypes': 0,
                'hetero_alleleic_j_haplotypes': 0,
                'example': '',
                'sequence': '',
            }

            haplos = session.query(HaplotypeEvidence)\
                .join(Sample)\
                .filter(HaplotypeEvidence.allele_id == novel.id)\
                .all()

            d_haps = 0
            j_haps = 0
            hetero_haps = 0
            best_hap = {'gene_type': '', 'hetero': False, 'count': 0, 'example': novel.samples[0].sample_name}

            for haplo in haplos:
                gene_type = 'D' if 'D' in haplo.hap_gene else 'J'
                if gene_type == 'D':
                    d_haps += 1
                else:
                    j_haps += 1

                counts = haplo.counts.split('),')
                hetero = len(counts) > 1

                if hetero and gene_type == 'J':
                    hetero_haps += 1

                novel_allele = novel.name.split('*')[1].upper()
                novel_count = 0

                try:
                    for count in counts:
                        if novel_allele + ' ' in count:
                            count = count.split('(')[1]
                            novel_counts = count.replace(')', '').replace(' ', '')
                            novel_count = max([int(c) for c in novel_counts.split(',')])
                except (AttributeError, IndexError, TypeError, ValueError):
                    print('Error in parsing haplotype counts: %s' % haplo.counts)
                    novel_count = 0

                if (best_hap['gene_type'] == '' or (best_hap['gene_type'] == 'D' and gene_type == 'J')
                        or (best_hap['hetero'] and not hetero) or best_hap['count'] < novel_count):
                    best_hap = {
                        'gene_type': gene_type,
                        'hetero': hetero,
                        'count': novel_count,
                        'example': haplo.sample.sample_name,
                    }

            result['j_haplotypes'] = j_haps
            result['d_haplotypes'] = d_haps
            result['hetero_alleleic_j_haplotypes'] = hetero_haps
            result['example'] = best_hap['example']
            result['sequence'] = novel.seq

            results[result['name']] = result

        return results


@ns.route('/ref_seqs/<string:species>')
class DataSetAPI(Resource):

    @digby_protected()
    def get(self, species):
        """ Returns the list of datasets available for the selected species """
        if species in vdjbase_dbs:
            return find_datasets(species)
        else:
            return list()


@ns.route('/dataset_info/<string:species>/<string:dataset>')
class DataSetInfoAPI(Resource):

    @digby_protected()
    def get(self, species, dataset):
        """Returns information and statistics on the dataset"""
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        session = vdjbase_dbs[species][dataset].get_session()
        stats = {}

        stats['description'] = vdjbase_dbs[species][dataset].description
        stats['total_subjects'] = session.query(Patient.id).count()
        stats['total_samples'] = session.query(Sample.id).count()
        stats['sex_count'] = session.query(Patient.sex, func.count(Patient.sex)).group_by(Patient.sex).order_by(
            func.count(Patient.sex).desc()).all()
        stats['study_count'] = session.query(Study.study_name, func.count(Sample.sample_name)).join(
            Sample, Sample.study_id == Study.id).group_by(Study.study_name).order_by(
                func.count(Sample.sample_name).desc()).all()
        stats['condition_count'] = session.query(Patient.disease_diagnosis_label,
                                                 func.count(Patient.disease_diagnosis_label)).group_by(
                                                     Patient.disease_diagnosis_label).order_by(
                                                         func.count(Patient.disease_diagnosis_label).desc()).all()
        stats['celltype_count'] = session.query(TissuePro.sub_cell_type, func.count(TissuePro.sub_cell_type)).group_by(
            TissuePro.sub_cell_type).order_by(func.count(TissuePro.sub_cell_type).desc()).all()
        stats['tissue_count'] = session.query(TissuePro.tissue_label, func.count(TissuePro.tissue_label)).group_by(
            TissuePro.tissue_label).order_by(func.count(TissuePro.tissue_label).desc()).all()
        for key in ('sex_count', 'study_count', 'condition_count', 'celltype_count', 'tissue_count'):
            stats[key] = [tuple(row) for row in stats[key]]
        studies = session.query(Study.study_name, Study.study_id, Study.lab_address, Study.num_subjects,
                                Study.num_samples, Study.pub_ids, Study.accession_reference).all()
        stats['studies'] = []

        madc_studies = []
        species_id = vdjbase_dbs[species][dataset].taxid
        if species_id in madc_index and dataset in madc_index[species_id]:
            dataset_recs = list(madc_index[species_id][dataset].values())
            madc_studies = [x['study_id'] for x in dataset_recs]
            madc_studies = list(set(madc_studies))

        for row in studies:
            row = row._asdict()
            row['subjects_in_vdjbase'] = session.query(Study.id).join(
                Patient, Patient.study_id == Study.id).filter(Study.study_name == row['study_name']).count()
            row['samples_in_vdjbase'] = session.query(Study.id).join(
                Sample, Sample.study_id == Study.id).filter(Study.study_name == row['study_name']).count()
            study_id = row['study_id']

            row['repertoires'] = ''
            study_id = row['study_id']
            if study_id and study_id in madc_studies:
                row['repertoires'] = '/repseq/download_study_script/' + species + '/' + study_id + '/' + dataset

            row['genotypes'] = ''
            if any(
                    existing_sample_files(species, dataset, [f])
                    for f in study_genotype_files(session, row['study_name'])):
                row['genotypes'] = '/repseq/download_study_genotypes/' + species + '/' + row[
                    'study_name'] + '/' + dataset
            row['haplotypes'] = ''
            if any(
                    existing_sample_files(species, dataset, [f])
                    for f in study_haplotype_files(session, row['study_name'])):
                row['haplotypes'] = '/repseq/download_study_haplotypes/' + species + '/' + row[
                    'study_name'] + '/' + dataset

            row['study_id'] = link_convert(row['study_id'])
            row['pub_ids'] = link_convert(row['pub_ids'])
            stats['studies'].append(row)

        stats['studies'].sort(key=lambda p: int(p['study_name'].replace('P', '')))

        return stats


@ns.route('/download_study_script/<string:species>/<string:study_id>/<string:dataset>')
class DownloadStudyScript(Resource):

    @digby_protected()
    def get(self, species, study_id, dataset):
        """Returns information and statistics on the dataset"""
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species] or not vdjbase_dbs[species][dataset].taxid:
            return None, 404

        species_id = vdjbase_dbs[species][dataset].taxid
        if species_id not in madc_index or dataset not in madc_index[species_id]:
            return None, 404

        files = [('https://madc.vdjbase.org/airr/v1/rearrangement/' + repertoire_id,
                  f'{study_id}_{dataset}_{repertoire_id}.tsv.gz')
                 for repertoire_id, row in madc_index[species_id][dataset].items() if row['study_id'] == study_id]

        return study_script(study_id, files, f'{study_id}_{dataset}_download.sh')


@ns.route('/download_study_genotypes/<string:species>/<string:study_name>/<string:dataset>')
class DownloadStudyGenotypes(Resource):

    @digby_protected()
    def get(self, species, study_name, dataset):
        """Returns a script that downloads the genotype file of each sample in the study"""
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        session = vdjbase_dbs[species][dataset].get_session()
        return study_file_script(species, dataset, study_name, study_genotype_files(session, study_name), 'genotypes')


@ns.route('/download_study_haplotypes/<string:species>/<string:study_name>/<string:dataset>')
class DownloadStudyHaplotypes(Resource):

    @digby_protected()
    def get(self, species, study_name, dataset):
        """Returns a script that downloads the haplotype files of each sample in the study"""
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        session = vdjbase_dbs[species][dataset].get_session()
        return study_file_script(species, dataset, study_name, study_haplotype_files(session, study_name), 'haplotypes')


def study_genotype_files(session, study_name):
    return [
        p[0] for p in session.query(Sample.genotype).join(Study, Sample.study_id == Study.id).filter(
            Study.study_name == study_name).order_by(Sample.sample_name).all()
    ]


def study_haplotype_files(session, study_name):
    return [
        p[0] for p in session.query(HaplotypesFile.file).join(
            SamplesHaplotype, SamplesHaplotype.haplotypes_file_id == HaplotypesFile.id).join(
                Sample, SamplesHaplotype.samples_id == Sample.id).join(Study, Sample.study_id == Study.id).filter(
                    Study.study_name == study_name).order_by(Sample.sample_name, HaplotypesFile.by_gene).all()
    ]


def existing_sample_files(species, dataset, paths):
    """Returns (url, file name) for each sample file path that exists on disk"""
    files = []
    for path in paths:
        if path:
            path = path.replace('samples/', '', 1)
            if isfile(os.path.join(VDJBASE_SAMPLE_PATH, species, dataset, path)):
                files.append(
                    (app.config['BACKEND_LINK'] +
                     '/'.join(['static/study_data/VDJbase/samples', species, dataset, path]), os.path.basename(path)))
    return files


def study_file_script(species, dataset, study_name, paths, kind):
    files = existing_sample_files(species, dataset, paths)
    if not files:
        return None, 404
    return study_script(study_name, files, f'{study_name}_{dataset}_{kind}_download.sh')


def study_script(study_id, files, script_name):
    """Returns a download script for a study: one curl line per (url, file name) pair"""
    script = f'# Download script for study {study_id}\n# Please note that the server has a download limit, to prevent abuse. If the HTTP code 503 is returned, the server is rate-limited and it will provide an indication of when you can retry.\n'
    script += ''.join(f'curl -w "HTTP code: %{{response_code}}" {url} > {file_name}\n' for url, file_name in files)

    return send_file(BytesIO(script.encode('utf-8')),
                     as_attachment=True,
                     download_name=script_name,
                     mimetype='text/plain')


# Convert some frequently occurring accession ids to links


def link_convert(item):
    res = []

    if not item:
        return None

    for el in item.split(','):
        for prefix in ['BioProject:', 'SRA:']:
            if prefix in el:
                el = el.replace(prefix, '')
        el = el.strip()

        if 'PMID:' in el:
            el = el.replace('PMID:', '')
            el = el.strip()
            el = f'https://pubmed.ncbi.nlm.nih.gov/{el}'
        elif ' ' not in el:  # general safety measure for things that won't translate
            if 'PRJNA' in el:
                el = f'https://www.ncbi.nlm.nih.gov/bioproject/?term={el}'
            elif 'PRJEB' in el:
                el = f'https://www.ebi.ac.uk/ena/browser/view/{el}'
            elif 'PRJCA' in el:
                el = f'https://ngdc.cncb.ac.cn/bioproject/browse/{el}'
            elif 'SRP' in el:
                el = f'https://www.ncbi.nlm.nih.gov/sra/?term={el}'

        res.append(el)

    return ','.join(res)


rep_sample_bool_values = {
    'synthetic': ('Synthetic', '(blank)'),
    'single_assignment': ('Single', '(blank)'),
}


@ns.route('/sample_info/<string:species>/<string:dataset>/<string:sample>')
class SampleInfoApi(Resource):

    @digby_protected()
    def get(self, species, dataset, sample):
        """ Returns information on the selected sample """

        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        return get_sample_info(species, dataset, sample), 200


@ns.route('/all_samples_info/<string:species>/<string:dataset>')
class AllSamplesInfoApi(Resource):

    @digby_protected()
    def get(self, species, dataset):
        """ Returns information on all samples """
        if species not in vdjbase_dbs or dataset not in vdjbase_dbs[species]:
            return None, 404

        cache_filename = f"{app.config['OUTPUT_PATH']}/airrseq_all_samples_info_{species}_{dataset}.pickle"
        if os.path.isfile(cache_filename):
            # check that the file is newer than the last revision dates of the databases
            # check that the file is newer than the last revision dates of the databases
            last_revision_time = None
            revision_times = [
                genomic_dbs[species][dataset].created for dataset in genomic_dbs[species].keys()
                if genomic_dbs[species][dataset].created
            ]
            if revision_times:
                last_revision_time = max(revision_times)

            if last_revision_time is None or (datetime.datetime.fromtimestamp(os.path.getmtime(cache_filename)) >
                                              last_revision_time):
                try:
                    with open(cache_filename, 'rb') as f:
                        return pickle.load(f), 200
                except Exception as error:
                    app.logger.error(f"Error loading cache file {cache_filename}: {error}")
                    os.remove(cache_filename)
            else:
                os.remove(cache_filename)

        metadata_list = []

        session = vdjbase_dbs[species][dataset].get_session()
        samples = session.query(Sample.sample_name).all()
        for sample in samples:
            metadata_list.append(get_sample_info(species, dataset, sample[0]))

        if not metadata_list:
            return None, 404

        with open(cache_filename, 'wb') as f:
            pickle.dump(metadata_list, f, pickle.HIGHEST_PROTOCOL)

        return metadata_list, 200


def get_sample_info(species, dataset, sample):
    session = vdjbase_dbs[species][dataset].get_session()
    attribute_query = []

    for col in sample_info_filters.keys():
        if sample_info_filters[col]['field'] is not None:
            attribute_query.append(sample_info_filters[col]['field'])

    info = session.query(*attribute_query)\
        .join(GenoDetection, GenoDetection.id == Sample.geno_detection_id)\
        .join(Patient, Patient.id == Sample.patient_id)\
        .join(SeqProtocol, SeqProtocol.id == Sample.seq_protocol_id)\
        .join(TissuePro, TissuePro.id == Sample.tissue_pro_id)\
        .join(DataPro, DataPro.id == Sample.data_pro_id) \
        .join(Study, Sample.study_id == Study.id)\
        .filter(Sample.sample_name == sample).one_or_none()

    if info:
        info = info._asdict()

        for k, v in info.items():
            if v:
                if isinstance(v, (datetime.datetime, datetime.date)):
                    info[k] = v.isoformat()

        haplotypes = session.query(HaplotypesFile.by_gene_s).join(SamplesHaplotype).join(Sample).filter(
            Sample.sample_name == sample).order_by(HaplotypesFile.by_gene_s).all()
        info['haplotypes'] = [(h[0]) for h in haplotypes]

    return info


filter_arguments = reqparse.RequestParser()
filter_arguments.add_argument('page_number', type=int, location='args')
filter_arguments.add_argument('page_size', type=int, location='args')
filter_arguments.add_argument('filter', type=str, location='args')
filter_arguments.add_argument('sort_by', type=str, location='args')
filter_arguments.add_argument('cols', type=str, location='args')


def parse_json_list(args, name, default):
    value = args[name]
    if value is None or value == '':
        return default
    try:
        value = json.loads(value)
    except json.JSONDecodeError as error:
        raise BadRequest(f'Invalid {name} JSON: {error.msg}') from error
    if not isinstance(value, list):
        raise BadRequest(f'{name} must be a JSON array')
    return value


def parse_query_arguments(args, fields, default_sort):
    cols = parse_json_list(args, 'cols', list(fields))
    if any(not isinstance(col, str) for col in cols):
        raise BadRequest('cols must contain only field names')

    filters = parse_json_list(args, 'filter', [])
    for spec in filters:
        if not isinstance(spec, dict) or not isinstance(spec.get('field'), str):
            raise BadRequest('filter must contain objects with a field name')
        field = spec['field']
        if field not in fields:
            raise BadRequest(f'Unknown filter field: {field}')
        if fields[field]['field'] is None and field not in ('dataset', 'allele', 'haplotypes', 'sample_id'):
            raise BadRequest(f'Cannot filter by {field}')
        if field == 'sample_id' and fields is sequence_filters:
            if spec.get('op', 'in') not in ('==', 'eq', 'in'):
                raise BadRequest('Invalid filter operator for sample_id')
            value = spec.get('value')
            if (not isinstance(value, dict) or
                    any(not isinstance(key, str) or not isinstance(names, list) or
                        any(not isinstance(name, str) for name in names) for key, names in value.items())):
                raise BadRequest('filter sample_id must map datasets to arrays of sample names')
            continue
        op = spec.setdefault('op', '==')
        if not isinstance(op, str):
            raise BadRequest('filter operator must be a string')
        if field == 'dataset':
            if op not in list_filter_operators or op in ('is_null', 'is_not_null'):
                raise BadRequest(f'Invalid filter operator for {field}')
        elif op not in Operator.OPERATORS:
            raise BadRequest(f'Invalid filter operator for {field}')
        elif op in ('any', 'not_any'):
            raise BadRequest(f'Invalid filter operator for {field}')
        if 'value' not in spec and op not in ('is_null', 'is_not_null'):
            raise BadRequest('filter must include a value')
        value = spec.get('value')
        if field == 'dataset' and op in ('>', 'gt', '<', 'lt', '>=', 'ge', '<=', 'le') and not isinstance(value, str):
            raise BadRequest('filter dataset requires a string value for comparisons')
        if value is None and op not in ('==', 'eq', '!=', 'ne', 'is_null', 'is_not_null'):
            raise BadRequest(f'filter {field} requires a non-null value')
        mapped_field = fields[field].get('fieldname', field)
        boolean_fields = rep_sequence_bool_values if fields is sequence_filters else rep_sample_bool_values
        if op in ('in', 'not_in') and not isinstance(value, list) and mapped_field not in boolean_fields:
            raise BadRequest(f'filter {field} requires an array value')
        if field in ('allele', 'haplotypes') and op not in ('==', 'eq', 'in'):
            raise BadRequest(f'Invalid filter operator for {field}')
        if (field in ('allele', 'haplotypes') or
                (field == 'similar' and op not in ('is_null', 'is_not_null'))) and not isinstance(value, list):
            raise BadRequest(f'filter {field} requires an array value')
        if isinstance(value, dict) or (isinstance(value, list) and
                                      any(isinstance(item, (dict, list)) for item in value)):
            raise BadRequest(f'Invalid filter value for {field}')
        if op in ('like', 'ilike', 'not_ilike') and not isinstance(value, str):
            raise BadRequest(f'filter {field} requires a string value')
        if (field in ('notes', 'notes_count') and isinstance(value, list) and
                op not in ('==', 'eq', '!=', 'ne', 'in', 'not_in')):
            raise BadRequest(f'Invalid filter operator for an array value: {field}')
        if (field in ('notes', 'notes_count') and isinstance(value, list) and '(blank)' in value and
                op not in ('==', 'eq', 'in')):
            raise BadRequest(f'Invalid blank filter operator for {field}')
        if (isinstance(value, list) and field not in ('dataset', 'allele', 'haplotypes', 'notes', 'notes_count') and
                mapped_field not in boolean_fields and '(blank)' not in value):
            if op in ('==', 'eq'):
                spec['op'] = 'in'
            elif op in ('!=', 'ne'):
                spec['op'] = 'not_in'
            elif op not in ('in', 'not_in'):
                raise BadRequest(f'Invalid filter operator for an array value: {field}')

    sort_specs = parse_json_list(args, 'sort_by', default_sort)
    for spec in sort_specs:
        if (not isinstance(spec, dict) or not isinstance(spec.get('field'), str) or
                spec.get('order') not in ('asc', 'desc')):
            raise BadRequest('sort_by must contain objects with a field and asc or desc order')
        if spec['field'] not in fields:
            raise BadRequest(f'Unknown sort_by field: {spec["field"]}')
        if fields[spec['field']]['field'] is None and spec['field'] != 'dataset':
            raise BadRequest(f'Cannot sort_by {spec["field"]}')
    return cols, filters, sort_specs


@ns.route('/samples/<string:species>/<string:dataset>')
class SamplesApi(Resource):

    @digby_protected()
    @api.expect(filter_arguments, validate=True)
    def get(self, species, dataset):
        """Return samples; cols, filter and sort_by are JSON arrays when supplied."""

        if species not in vdjbase_dbs or set(dataset.split(',')).difference(set(vdjbase_dbs[species])):
            return list(), 404

        args = filter_arguments.parse_args(request)

        required_cols, filter, sort_specs = parse_query_arguments(args, sample_info_filters, [])
        if 'sample_name' not in required_cols:
            required_cols.append('sample_name')
        if 'dataset' not in required_cols:
            required_cols.append('dataset')
        if 'repertoire_id' not in required_cols:
            required_cols.append('repertoire_id')
        if 'species_id' not in required_cols:
            required_cols.append('species_id')

        for col in required_cols:
            if col not in sample_info_filters.keys():
                raise BadRequest(f'Unknown cols field: {col}')

        if 'genotype' in required_cols:  # needed to compose paths to files
            for field in ('patient_name', 'study_name'):
                if field not in required_cols:
                    required_cols.append(field)
            required_cols.append('genotypes')
            required_cols.append('genotype_stats')
            required_cols.append('genotype_report')

        query_cols = list(required_cols)
        hidden_sort_cols = set()
        for spec in sort_specs:
            field = spec['field']
            if field in sample_info_filters and field not in query_cols and field not in ('sample_id', 'dataset'):
                if sample_info_filters[field]['field'] is None:
                    raise BadRequest(f'Cannot sort by {field}')
                query_cols.append(field)
                hidden_sort_cols.add(field)

        attribute_query = [sample_info_filters['sample_id']['field']
                           ]  # the query requires the first field to be from Sample

        for col in query_cols:
            if col != 'sample_id' and sample_info_filters[col]['field'] is not None:
                attribute_query.append(sample_info_filters[col]['field'])

        attribute_query.append(Sample.id)

        ret = find_vdjbase_samples(attribute_query, species, dataset.split(','), filter)

        total_size = len(ret)

        uniques = {}

        for f in required_cols:
            uniques[f] = []

        uniques['dataset'] = dataset.split(',')

        # special column for names by dataset

        uniques['names_by_dataset'] = {}
        filter_applied = len(filter) > 0
        if filter_applied:
            for dataset in uniques['dataset']:
                uniques['names_by_dataset'][dataset] = []

        for s in ret:
            for f in required_cols:
                if sample_info_filters[f]['field'] is not None and 'no_uniques' not in sample_info_filters[f]:
                    el = s[f]
                    if isinstance(el, (datetime.datetime, datetime.date)):
                        el = el.date().isoformat()
                    elif isinstance(el, bool):
                        if f in rep_sample_bool_values:
                            el = rep_sample_bool_values[f][0 if el else 1]
                    if (not isinstance(el, str) or len(el) > 0) and el not in uniques[f]:
                        uniques[f].append(el)
                    if (sample_info_filters[f]['field'].type.python_type is
                            str) and len(el) == 0 and '(blank)' not in uniques[f]:
                        uniques[f].append('(blank)')

            if filter_applied:
                uniques['names_by_dataset'][s['dataset']].append(s['sample_name'])

        def name_sort_key(name):
            name = name.split('_')
            for i in range(len(name)):
                name[i] = name[i][1:].zfill(4)
            return name

        def num_sort_key(x):
            if x is None or x == '':
                return -1
            else:
                try:
                    return float(x)
                except (TypeError, ValueError, OverflowError):
                    return 0

        for f in required_cols:
            try:
                if 'sort' in sample_info_filters[f] and sample_info_filters[f]['sort'] == 'underscore':
                    uniques[f].sort(key=name_sort_key)
                elif 'sort' in sample_info_filters[f] and sample_info_filters[f]['sort'] == 'numeric':
                    uniques[f].sort(key=num_sort_key)
                elif f != 'names_by_dataset':
                    uniques[f].sort(key=lambda x: (x is None or x == '', x))
            except TypeError:
                pass

        if 'haplotypes' in required_cols:
            uniques['haplotypes'] = []
            for dset in dataset.split(','):
                session = vdjbase_dbs[species][dset].get_session()
                haplotypes = session.query(HaplotypesFile.by_gene_s).distinct().order_by(HaplotypesFile.by_gene_s).all()
                x = [(h[0]) for h in haplotypes]
                uniques['haplotypes'].extend(x)
            uniques['haplotypes'] = list(set(uniques['haplotypes']))

        if len(sort_specs) == 0:
            sort_specs = [{'field': 'name', 'order': 'asc'}]

        for spec in sort_specs:
            f = spec['field']
            if f in sample_info_filters.keys():
                if 'sort' in sample_info_filters[f] and sample_info_filters[f]['sort'] == 'underscore':
                    ret = sorted(ret, key=lambda x: name_sort_key(x[f]), reverse=(spec['order'] == 'desc'))
                elif 'sort' in sample_info_filters[f] and sample_info_filters[f]['sort'] == 'numeric':
                    ret = sorted(ret, key=lambda x: num_sort_key(x[f]), reverse=(spec['order'] == 'desc'))
                else:
                    ret = sorted(ret,
                                 key=lambda x: ((x[f] is None or x[f] == ''), x[f]),
                                 reverse=(spec['order'] == 'desc'))

        if args['page_size']:
            if 'page_number' not in args or args['page_number'] is None:
                return 404, None
            first = (args['page_number']) * args['page_size']
            ret = ret[first:first + args['page_size']]

        for rec in ret:
            for col in hidden_sort_cols:
                rec.pop(col, None)
            for k, v in rec.items():
                if isinstance(v, (datetime.datetime, datetime.date)):
                    rec[k] = v.date().isoformat()
                elif isinstance(v, decimal.Decimal):
                    rec[k] = '%0.2f' % v

        if 'genotypes' in required_cols:
            for r in ret:
                r['genotypes'] = {}
                r['genotypes']['analysis'] = json.dumps({
                    'species': species,
                    'repSeqs': [r['dataset']],
                    'name': r['sample_name'],
                    'sort_order': 'Locus'
                })

                if r['repertoire_id'] and r['species_id'] and r['species_id'] in madc_index and r[
                        'dataset'] in madc_index[r['species_id']] and r['repertoire_id'] in madc_index[r['species_id']][
                            r['dataset']]:
                    r['genotypes']['madc_url'] = f"https://madc.vdjbase.org/airr/v1/rearrangement/{r['repertoire_id']}"
                else:
                    r['genotypes']['madc_url'] = ''

                r['genotypes']['path'] = app.config['BACKEND_LINK']
                sp = '/'.join(['static/study_data/VDJbase/samples', species, r['dataset']]) + '/'
                r['genotypes']['tigger'] = sp + r['genotype'].replace('samples', '') if r['genotype_stats'] else ''
                r['genotypes']['ogrdbstats'] = sp + r['genotype_stats'].replace('samples',
                                                                                '') if r['genotype_stats'] else ''
                r['genotypes']['ogrdbplot'] = sp + r['genotype_report'].replace('samples',
                                                                                '') if r['genotype_report'] else ''
                del r['genotype_stats']
                del r['genotype_report']

                session = vdjbase_dbs[species][r['dataset']].get_session()
                igsnper_path = session.query(
                    Sample.igsnper_plot_path,
                    Sample.genotype_report).filter(Sample.sample_name == r['sample_name']).one_or_none()

                if igsnper_path is not None and igsnper_path[0] is not None:
                    r['genotypes']['igsnper'] = '/'.join(
                        ['static/study_data/VDJbase/samples', species, r['dataset'], igsnper_path[0]])
                else:
                    r['genotypes']['igsnper'] = ''

        if 'haplotypes' in required_cols:
            for r in ret:
                session = vdjbase_dbs[species][r['dataset']].get_session()
                haplotypes = session.query(Sample.sample_name, func.group_concat(HaplotypesFile.by_gene_s),
                                           func.group_concat(HaplotypesFile.file))
                h = haplotypes.filter(Sample.sample_name == r['sample_name'])\
                    .join(SamplesHaplotype, SamplesHaplotype.samples_id == Sample.id)\
                    .join(HaplotypesFile, HaplotypesFile.id == SamplesHaplotype.haplotypes_file_id)\
                    .one_or_none()
                if h is not None and h[1] is not None:
                    r['haplotypes'] = {}
                    r['haplotypes']['path'] = app.config['BACKEND_LINK']
                    for (hap, filename) in zip(h[1].split(','), h[2].split(',')):
                        filename = filename.replace('samples/', '')
                        fp = os.path.join(VDJBASE_SAMPLE_PATH, species, r['dataset'], filename)
                        sp = '/'.join(['static/study_data/VDJbase/samples', species, r['dataset'], filename])
                        if isfile(fp):
                            r['haplotypes'][hap] = {}
                            r['haplotypes'][hap]['analysis'] = json.dumps({
                                'species': species,
                                'repSeqs': [r['dataset']],
                                'name': r['sample_name'],
                                'hap_gene': hap,
                                'sort_order': 'Locus'
                            })
                            r['haplotypes'][hap]['rabhit'] = sp
                else:
                    r['haplotypes'] = ''

        return {
            'samples': ret,
            'uniques': uniques,
            'total_items': total_size,
            'page_size': args['page_size'],
            'pages': ceil((total_size * 1.0) / args['page_size']) if args['page_size'] else 1
        }, 200


def apply_boolean_label_filter(field, boolean_labels):
    """Rewrite a public boolean-label filter into Python-boolean membership.

    Label strings cannot bind against a boolean column, and a list value is rejected under '=='
    regardless of element type; rewriting the spec to membership with Python booleans binds
    single- and multi-label values. Mutates `field` in place: a blank-free value rewrites `op` and
    `value`, while a selected '(blank)' label rebuilds it as an or composition carrying the
    caller's `model`/`field` mapping into each branch.

    A selected '(blank)' label means "no determination was made" — on a nullable boolean column
    that is NULL, and SQL membership silently excludes such rows (issue #75). Every non-boolean
    field expands '(blank)' with an explicit IS NULL clause, so blank values become
    or(IN(booleans), IS NULL) here too. sqlalchemy-filters binds boolean composition from an 'or'
    key rather than `op`, mirroring the non-boolean blank expansion in find_vdjbase_samples and
    find_vdjbase_sequences.
    """
    labels = boolean_labels[field['field']]
    if field.get('op', '==') not in ('==', 'eq', 'in'):
        raise BadRequest(f"Invalid boolean filter operator for {field['field']}")
    values = field['value']
    if isinstance(values, str):
        values = [values]
    if not isinstance(values, list) or any(value not in labels for value in values):
        raise BadRequest(f"Invalid boolean filter value for {field['field']}")
    booleans = [value == labels[0] for value in values]

    if '(blank)' not in values:
        field['op'] = 'in'
        field['value'] = booleans
        return

    spec = {'model': field['model'], 'field': field['field']}
    field.clear()
    field.update({'or': [
        {**spec, 'op': 'in', 'value': booleans},
        {**spec, 'op': 'is_null'},
    ]})


def find_vdjbase_samples(attribute_query, species, datasets, filter, selected_samples=None):
    hap_filters = None
    allele_filters = None
    dataset_filters = []
    filter_spec = []

    for f in list(filter):
        try:
            if f['field'] == 'haplotypes':
                hap_filters = f
            elif f['field'] == 'allele':
                allele_filters = f
            elif f['field'] == 'dataset':
                dataset_filters.append(f)
            else:
                f['model'] = sample_info_filters[f['field']]['model']
                if 'fieldname' in sample_info_filters[f['field']]:
                    f['field'] = sample_info_filters[f['field']]['fieldname']
                if f['field'] in rep_sample_bool_values and f.get('op') not in ('is_null', 'is_not_null'):
                    apply_boolean_label_filter(f, rep_sample_bool_values)
                elif f.get('value') == '(blank)' or (isinstance(f.get('value'), list) and '(blank)' in f['value']):
                    value_specs = [
                        {
                            'model': sample_info_filters[f['field']]['model'],
                            'field': f['field'],
                            'op': 'is_null',
                            'value': ''
                        },
                        {
                            'model': sample_info_filters[f['field']]['model'],
                            'field': f['field'],
                            'op': '==',
                            'value': ''
                        },
                    ]

                    values = f['value'] if isinstance(f['value'], list) else [f['value']]
                    for v in values:
                        if v != '(blank)':
                            value_specs.append({
                                'model': sample_info_filters[f['field']]['model'],
                                'field': f['field'],
                                'op': '==',
                                'value': v
                            })

                    f = {'or': value_specs}

                filter_spec.append(f)

        except Exception as error:
            raise BadRequest(f'Bad filter string: {f}: {error}')
    ret = []

    if len(dataset_filters) > 0:
        apply_filter_to_list(datasets, dataset_filters)

    for dset in datasets:
        session = vdjbase_dbs[species][dset].get_session()

        # Issue #101: the download reports are samples-oriented and query their metadata per dataset, so a client's
        # filters narrow the ticked selection inside each dataset rather than filtering the dataset as a whole.
        # selected_samples maps a dataset to the sample names ticked within it; None leaves the API query as it is,
        # and a dataset absent from that mapping or ticked with nothing contributes no rows rather than all of its
        # samples -- the rule find_vdjbase_sequences follows for alleles.
        if selected_samples is not None:
            if not selected_samples.get(dset):
                continue
            selected_names = list(selected_samples[dset])
        else:
            selected_names = None

        query = session.query(*attribute_query)\
            .join(GenoDetection, Sample.geno_detection_id == GenoDetection.id)\
            .join(Patient, Sample.patient_id == Patient.id)\
            .join(SeqProtocol, Sample.seq_protocol_id == SeqProtocol.id)\
            .join(TissuePro, Sample.tissue_pro_id == TissuePro.id)\
            .join(DataPro, Sample.data_pro_id == DataPro.id)\
            .join(Study, Sample.study_id == Study.id)

        query = apply_filters(query, filter_spec)

        if selected_names is not None:
            query = query.filter(Sample.sample_name.in_(selected_names))

        if hap_filters:
            hap_samples = session.query(
                Sample.sample_name.distinct()).join(SamplesHaplotype).join(HaplotypesFile).filter(
                    HaplotypesFile.by_gene_s.in_(hap_filters['value']))
            query = query.filter(Sample.sample_name.in_(hap_samples))

        if allele_filters:
            allele_samples = session.query(
                Sample.sample_name.distinct()).join(AllelesSample, Sample.id == AllelesSample.sample_id).join(
                    Allele,
                    Allele.id == AllelesSample.allele_id).filter(Allele.name.in_(allele_filters['value'])).all()

            if allele_samples is None:
                allele_samples = []

            query = query.filter(Sample.sample_name.in_([s[0] for s in allele_samples]))

        res = query.all()

        for r in res:
            s = r._asdict()
            for k, v in s.items():
                if isinstance(v, (datetime.datetime, datetime.date)):
                    s[k] = v.date().isoformat()
                if v is None:
                    s[k] = ''
            s['dataset'] = dset
            s['id'] = '%s.%d' % (dset, s['id'])
            ret.append(s)
    return ret


rep_sequence_bool_values = {
    'is_single_allele': ('Unambiguous', '(blank)'),
    'low_confidence': ('Low Confidence', '(blank)'),
    'novel': ('Novel', '(blank)'),
}


@ns.route('/sequences/<string:species>/<string:dataset>')
class SequencesApi(Resource):

    @digby_protected()
    @api.expect(filter_arguments, validate=True)
    @api.response(400, 'page_number must be specified if page_size is specified')
    def get(self, species, dataset):
        """Return sequences; cols, filter and sort_by are JSON arrays when supplied."""

        if species not in vdjbase_dbs or set(dataset.split(',')).difference(set(vdjbase_dbs[species])):
            return list()

        args = filter_arguments.parse_args(request)
        if (args['page_size'] and args['page_size'] <= 0) or (args['page_number'] and args['page_number'] < 0):
            return list()

        required_cols, seq_filter, sort_specs = parse_query_arguments(
            args, sequence_filters, [{'field': 'name', 'order': 'asc'}])

        for col in required_cols:
            try:
                if col not in sequence_filters.keys():
                    print('bad column in request: %s' % col)
                    return list(), 404
            except Exception:
                raise BadRequest('Bad filter string %s' % args['filter'])

        if 'gene_name' in required_cols:
            required_cols.append('igsnper_plot_path')

        query_cols = list(required_cols)
        hidden_sort_cols = set()
        for field in ['name'] + [spec['field'] for spec in sort_specs]:
            if field in sequence_filters and field not in query_cols and field != 'dataset':
                if sequence_filters[field]['field'] is None:
                    raise BadRequest(f'Cannot sort by {field}')
                query_cols.append(field)
                hidden_sort_cols.add(field)

        datasets = dataset.split(',')
        ret, query_cols, aliases = find_vdjbase_sequences(species, datasets, query_cols, seq_filter)
        hidden_sort_cols.difference_update(aliases)
        if 'notes_count' in hidden_sort_cols and 'notes' not in required_cols:
            hidden_sort_cols.add('notes')
        required_cols = [col for col in query_cols if col not in hidden_sort_cols]
        total_size = len(ret)

        uniques = {}
        for f in required_cols:
            uniques[f] = []

        for s in ret:
            for f in required_cols:
                if sequence_filters[f]['field'] is not None and 'no_uniques' not in sequence_filters[f] and f in s:
                    el = s[f]
                    if isinstance(el,
                                  (datetime.datetime, datetime.date
                                   )):  # convert and add to uniques. Can't convert the returned records until we sort
                        el = el.date().isoformat()
                    elif isinstance(el, decimal.Decimal):
                        el = '%0.2f' % el
                    elif isinstance(el, bool):
                        if f in rep_sequence_bool_values:
                            el = rep_sequence_bool_values[f][0 if el else 1]
                    if (not isinstance(el, str) or len(el) > 0) and el not in uniques[f]:
                        uniques[f].append(el)
                    if isinstance(el, str) and len(el) == 0 and '(blank)' not in uniques[f]:
                        uniques[f].append('(blank)')

        uniques['dataset'] = dataset.split(',')

        # For gene order, it would be a good idea if datasets from the same species!
        # really need some way of merging gene order from several sets

        session = vdjbase_dbs[species][datasets[0] if datasets else dataset.split(',')[0]].get_session()
        gene_order = session.query(Gene.name, Gene.alpha_order).all()
        gene_order = {x[0]: x[1] for x in gene_order}

        def allele_sort_key(name):
            if '*' in name:
                gene = name.split('*')
            else:
                gene = (name, '')

            return ((gene_order[gene[0]] if gene[0] in gene_order else 999, gene[1]))

        def num_sort_key(x):
            if x is None or x == '':
                return -1
            else:
                try:
                    return float(x)
                except (TypeError, ValueError, OverflowError):
                    return 0

        for f in required_cols:
            try:
                if 'sort' in sequence_filters[f] and sequence_filters[f]['sort'] == 'allele':
                    uniques[f].sort(key=allele_sort_key)
                elif 'sort' in sequence_filters[f] and sequence_filters[f]['sort'] == 'numeric':
                    uniques[f].sort(key=num_sort_key)
                else:
                    uniques[f] = list(set([x for x in sorted(uniques[f], key=lambda x: (x is None or x == '', x))]))
            except TypeError:
                pass

        if len(sort_specs) > 0:
            for spec in sort_specs:
                if spec['field'] in sequence_filters.keys():
                    f = spec['field']
                    if 'sort' in sequence_filters[f] and sequence_filters[f]['sort'] == 'numeric':
                        ret = sorted(ret, key=lambda x: num_sort_key(x.get(f)), reverse=(spec['order'] == 'desc'))
                    else:
                        ret = sorted(ret,
                                     key=lambda x: ((x.get(f) is None or x.get(f) == ''), x.get(f)),
                                     reverse=(spec['order'] == 'desc'))
        else:
            ret = sorted(ret, key=lambda x: allele_sort_key(x['name']))

        if args['page_size']:
            if 'page_number' not in args or args['page_number'] is None:
                # Raised, not returned: returning a werkzeug HTTPException makes flask-restx try to
                # JSON-serialise it, so the message never reaches the client (issue #74).
                raise BadRequest('page_number must be specified if page_size is specified')

            first = (args['page_number']) * args['page_size']
            ret = ret[first:first + args['page_size']]

        for rec in ret:
            for col in hidden_sort_cols:
                rec.pop(col, None)
            for k, v in rec.items():
                if isinstance(v, (datetime.datetime, datetime.date)):
                    rec[k] = v.date().isoformat()
                elif isinstance(v, decimal.Decimal):
                    rec[k] = '%0.2f' % v

        extra_cols = []

        # determine the alias mapping to ref sets
        # here we re-use the same session that was used for gene order
        # to allow multiple sets from a locus to be displayed at once, the
        # alias mapping must be the same for all datasets
        try:
            aliases = session.query(AlleleAliasSets.set_name, AlleleAliasSets.alias_number).all()
        except SQLAlchemyError:
            aliases = []

        for alias in aliases:
            extra_cols.append({
                'id': f'alias_{alias[1]}',
                'name': alias[0],
                'hidden': False,
                'type': 'string',
                'size': 'small-col',
                'description': f'name in {alias[0]} set, if included in that set'
            })

        return {
            'samples': ret,
            'uniques': uniques,
            'total_items': total_size,
            'extra_cols': extra_cols,
            'page_size': args['page_size'],
            'pages': ceil((total_size * 1.0) / args['page_size']) if args['page_size'] else 1
        }


def numeric_count_value(value):
    if value is None or value == '(blank)':
        return value
    try:
        if isinstance(value, bool):
            raise ValueError('boolean is not a count')
        if isinstance(value, str):
            try:
                number = int(value)
            except ValueError:
                number = float(value)
        else:
            number = value if isinstance(value, int) else float(value)
        if not isfinite(number):
            raise ValueError('count is not finite')
    except (TypeError, ValueError, OverflowError) as error:
        raise BadRequest('filter notes_count requires numeric values') from error
    return number


def apply_aggregate_filter(query, spec):
    expression = sequence_filters[spec['field']]['field']
    value = spec.get('value')
    if spec['field'] == 'notes_count' and spec.get('op') not in ('is_null', 'is_not_null'):
        value = [numeric_count_value(item) for item in value] if isinstance(value, list) else numeric_count_value(value)
    if (isinstance(value, list) and '(blank)' in value) or value == '(blank)':
        values = [value] if isinstance(value, str) else value
        conditions = [expression.is_(None), expression == '']
        conditions.extend(expression == item for item in values if item != '(blank)')
        return query.having(or_(*conditions))

    try:
        operator = Operator(spec.get('op'))
        if operator.arity == 1:
            condition = operator.function(expression)
        elif isinstance(value, list) and operator.operator in ('==', 'eq'):
            condition = expression.in_(value)
        elif isinstance(value, list) and operator.operator in ('!=', 'ne'):
            condition = expression.not_in(value)
        else:
            condition = operator.function(expression, value)
    except (ArgumentError, BadFilterFormat, TypeError, ValueError) as error:
        raise BadRequest(f'Bad filter for {spec["field"]}: {error}') from error
    return query.having(condition)


def find_vdjbase_sequences(species, datasets, required_cols, seq_filter, selected_samples=None):
    sample_id_filter = None
    filter_spec = []
    dataset_filters = []
    aggregate_filters = []
    if seq_filter:
        for f in seq_filter:
            try:
                if f['field'] == 'sample_id':
                    sample_id_filter = f
                elif f['field'] == 'dataset':
                    #                        f['model'] = 'dataset_table'
                    dataset_filters.append(f)
                elif f['field'] in ('notes', 'notes_count'):
                    aggregate_filters.append(f)
                else:
                    if f['field'] == 'similar' and f.get('op') not in ('is_null', 'is_not_null'):
                        value = []
                        for v in f['value']:
                            if v != '(blank)':
                                value.append('|' + v.replace(',', '|') + '|')
                            else:
                                value.append(v)
                        f['value'] = value
                    f['model'] = sequence_filters[f['field']]['model']
                    if 'fieldname' in sequence_filters[f['field']]:
                        f['field'] = sequence_filters[f['field']]['fieldname']
                    if f['field'] in rep_sequence_bool_values and f.get('op') not in ('is_null', 'is_not_null'):
                        apply_boolean_label_filter(f, rep_sequence_bool_values)
                    elif f.get('value') == '(blank)' or (isinstance(f.get('value'), list) and '(blank)' in f['value']):
                        value_specs = [
                            {
                                'model': sequence_filters[f['field']]['model'],
                                'field': f['field'],
                                'op': 'is_null',
                                'value': ''
                            },
                            {
                                'model': sequence_filters[f['field']]['model'],
                                'field': f['field'],
                                'op': '==',
                                'value': ''
                            },
                        ]

                        values = f['value'] if isinstance(f['value'], list) else [f['value']]
                        for v in values:
                            if v != '(blank)':
                                value_specs.append({
                                    'model': sequence_filters[f['field']]['model'],
                                    'field': f['field'],
                                    'op': '==',
                                    'value': v
                                })

                        f = {'or': value_specs}

                    filter_spec.append(f)
            except Exception as e:
                raise BadRequest(f'Bad filter string: {f}: {e}')

    if 'notes_count' in required_cols and 'notes' not in required_cols:
        required_cols.append('notes')
    ret = []
    if len(dataset_filters) > 0:
        apply_filter_to_list(datasets, dataset_filters)
    if not datasets:
        return [], required_cols, {}

    # determine aliases - these must be the same for each dataset in the list
    # i.e. the same aliases must be used, and must have the same mapping in AlleleAliasSets

    required_cols = [x for x in required_cols if not x.startswith('alias_')]
    session = vdjbase_dbs[species][datasets[0]].get_session()

    try:
        aliases = session.query(AlleleAliasSets.set_name, AlleleAliasSets.alias_number).all()
    except SQLAlchemyError:
        aliases = []

    alias_dict = {f'alias_{alias[1]}': alias[0] for alias in aliases}

    required_cols.extend([f'alias_{alias[1]}' for alias in aliases])

    for dset in datasets:
        session = vdjbase_dbs[species][dset].get_session()

        # include any aliases in use in as the front end may not know to ask for them
        # exclude any aliases the front end is asking for which may not be part of this dataset

        attribute_query = []

        for col in required_cols:
            if sequence_filters[col]['field'] is not None:
                attribute_query.append(sequence_filters[col]['field'])

        if 'name' not in required_cols:
            attribute_query.insert(0, Allele.name)
        query = session.query(*attribute_query).select_from(Allele).join(Gene, Allele.gene_id == Gene.id)

        if 'notes' in required_cols or 'notes_count' in required_cols or aggregate_filters:
            query = query.outerjoin(AlleleConfidenceReport,
                                    Allele.id == AlleleConfidenceReport.allele_id).group_by(Allele.id)

        try:
            query = apply_filters(query, filter_spec)
        except (BadFilterFormat, FieldNotFound) as error:
            raise BadRequest(f'Bad filter string: {error}') from error
        for spec in aggregate_filters:
            query = apply_aggregate_filter(query, spec)

        if selected_samples is not None:
            # Issue #99: the download reports are samples-oriented and their sequence export is queried per dataset,
            # so alleles have to be narrowed here too — they hang off samples through AllelesSample, and without this
            # filter ticking one sample out of two changes which metadata rows come back but never which alleles.
            # selected_samples maps a dataset to the sample names ticked within it; None leaves the API query as it is.
            selected_names = list(selected_samples.get(dset, []))
            linked_allele_ids = []
            if len(selected_names) > 0:
                linked = session.query(AllelesSample.allele_id)
                linked = linked.join(Sample, AllelesSample.sample_id == Sample.id)
                linked = linked.filter(Sample.sample_name.in_(selected_names))
                linked_allele_ids = [x[0] for x in linked.all()]
            if len(linked_allele_ids) == 0:
                continue
            query = query.filter(Allele.id.in_(linked_allele_ids))

        res = query.all()

        required_names = []
        appears = {}

        if sample_id_filter is not None:
            required_ids = []
            if dset in sample_id_filter['value']:
                for id in sample_id_filter['value'][dset]:
                    required_ids.append(id)

            alleles_with_samples = session.query(Allele) \
                .join(AllelesSample) \
                .join(Sample) \
                .filter(Sample.sample_name.in_(required_ids)).all()

            for a in alleles_with_samples:
                appearances = session.query(AllelesSample.patient_id) \
                    .filter(AllelesSample.hap == 'geno') \
                    .filter(AllelesSample.allele_id == a.id) \
                    .join(Sample) \
                    .filter(Sample.sample_name.in_(required_ids)) \
                    .filter(AllelesSample.hap == 'geno') \
                    .distinct().count()

                if a.similar is not None and a.similar != '':
                    sims = a.similar.split(', ')
                    for sim in sims:
                        sim = sim.replace('|', '')
                        appearances += session.query(AllelesSample.patient_id) \
                            .join(Allele) \
                            .filter(AllelesSample.hap == 'geno') \
                            .filter(Allele.name.ilike(sim)) \
                            .distinct().count()

                required_names.append(a.name)
                appears[a.name] = appearances

        for r in res:
            if sample_id_filter is None or r.name in required_names:
                s = r._asdict()

                if len(required_names) > 0:
                    s['appears'] = appears[r.name]

                for k, v in s.items():
                    if k == 'similar' and v is not None:
                        s[k] = v.replace('|', '')
                if 'name' not in required_cols:
                    s.pop('name', None)
                s['dataset'] = dset

                if 'igsnper_plot_path' in s and s['igsnper_plot_path'] is not None and len(s['igsnper_plot_path']) > 0:
                    s['igsnper_plot_path'] = '/'.join([
                        app.config['BACKEND_LINK'], 'static/study_data/VDJbase/samples', species, dset,
                        s['igsnper_plot_path']
                    ])
                else:
                    s['igsnper_plot_path'] = ''

                ret.append(s)

    return ret, required_cols, alias_dict


@ns.route('/all_subjects_genotype/<string:species>')
class AllSubjectsGenotypeApi(Resource):

    @digby_protected()
    def get(self, species):
        """ Return genotypes for all subjects of the specified species in the specified data type """

        if species not in vdjbase_dbs:
            return None, 404

        cache_filename = f"{app.config['OUTPUT_PATH']}/airrseq_all_subjects_genotype_{species}.pickle"
        if os.path.isfile(cache_filename):
            # check that the file is newer than the last revision dates of the databases
            # check that the file is newer than the last revision dates of the databases
            last_revision_time = None
            revision_times = [
                genomic_dbs[species][dataset].created for dataset in genomic_dbs[species].keys()
                if genomic_dbs[species][dataset].created
            ]
            if revision_times:
                last_revision_time = max(revision_times)

            if last_revision_time is None or (last_revision_time and datetime.datetime.fromtimestamp(
                    os.path.getmtime(cache_filename)) > last_revision_time):
                try:
                    with open(cache_filename, 'rb') as f:
                        return pickle.load(f), 200
                except Exception as e:
                    app.logger.error(f"Error loading cache file {cache_filename}: {e}")
                    os.remove(cache_filename)
            else:
                os.remove(cache_filename)

        all_subjects = []
        for dataset in vdjbase_dbs[species].keys():
            session = vdjbase_dbs[species][dataset].get_session()
            subjects = session.query(Patient.patient_name).all()
            all_subjects.extend(subjects)

        all_subjects = sorted(list(set([s[0] for s in all_subjects])))

        genotype_sets = []

        for subject_name in all_subjects:
            genotypes = []
            for dataset in vdjbase_dbs[species].keys():
                genotype = single_genotype(species, dataset, subject_name)
                if genotype:
                    genotypes.append(genotype)
            if genotypes:
                genotype_sets.append({
                    'subject_name': subject_name,
                    'GenotypeSet': {
                        'receptor_genotype_set_id': 'airrseq_genotype_set_' + subject_name,
                        'genotype_class_list': genotypes
                    }
                })

        if not genotype_sets:
            return None, 404

        with open(cache_filename, 'wb') as f:
            pickle.dump(genotype_sets, f, pickle.HIGHEST_PROTOCOL)

        return genotype_sets, 200


@ns.route('/genotype/<string:species>/<string:subject_name>')
class GenotypeApi(Resource):

    @digby_protected()
    def get(self, species, subject_name):
        """ Returns the inferred genotype (in MiAIRR format) of the specified subject """

        if species not in vdjbase_dbs:
            return None, 404

        genotypes = []

        for dataset in vdjbase_dbs[species].keys():
            genotype = single_genotype(species, dataset, subject_name)
            if genotype:
                genotypes.append(genotype)

        if not genotypes:
            return None, 404

        ret = {
            'GenotypeSet': {
                'receptor_genotype_set_id': 'Tigger_genotype_set_' + subject_name,
                'genotype_class_list': genotypes
            }
        }

        return ret, 200


def single_genotype(species, dataset, subject_name):
    """The repertoire genotype of one subject in one dataset.

    A subject can hold several samples; Sample.id DESC selects the most recently inserted one, and any
    others are named under excluded_samples so that their alleles going unreported is visible to the
    client rather than lost silently (issue #78). Returns None when this dataset holds no such sample.
    """

    session = vdjbase_dbs[species][dataset].get_session()
    samples = session.query(Sample).join(
        Patient, Sample.patient_id == Patient.id).filter(Patient.patient_name == subject_name) \
        .order_by(Sample.id.desc()).all()

    if len(samples) == 0:
        return None

    sample = samples[0]

    genotype = process_repseq_genotype(sample.sample_name, [], session, False)
    germline_set = {
        'V': sample.geno_detection.aligner_reference_v,
        'D': sample.geno_detection.aligner_reference_d,
        'J': sample.geno_detection.aligner_reference_j,
    }
    documented = []
    undocumented = []
    deleted = []
    for row in genotype.itertuples():
        gene_type = row.gene[3]

        if gene_type not in germline_set.keys():
            continue

        if row.alleles == 'Del':
            deleted.append({'label': row.gene, 'germline_set_ref': germline_set[gene_type], 'phasing': 0})
        for allele in row.GENOTYPED_ALLELES.split(','):
            allele_name = row.gene + '*' + allele
            res = session.query(Allele.seq, Allele.novel).filter(Allele.name == allele_name).one_or_none()
            if res:
                seq, novel = res

                if novel:
                    undocumented.append({
                        'allele_name': allele_name,
                        'germline_set_ref': germline_set[gene_type],
                        'sequence': seq,
                        'phasing': 0
                    })
                else:
                    documented.append({'label': allele_name, 'germline_set_ref': germline_set[gene_type], 'phasing': 0})
    ret = {
        'receptor_genotype_id': 'Tigger_genotype_' + sample.sample_name + '_' + dataset,
        'locus': dataset,
        'documented_alleles': documented,
        'undocumented_alleles': undocumented,
        'deleted_genes': deleted,
        'inference_process': 'repertoire_sequencing',
        'genotyping_tool': sample.geno_detection.geno_tool,
        'genotyping_tool_version': sample.geno_detection.geno_ver,
    }
    if len(samples) > 1:
        ret['excluded_samples'] = [s.sample_name for s in samples[1:]]
    return ret


def find_rep_filter_params(species, datasets):
    if species not in vdjbase_dbs or set(datasets).difference(set(vdjbase_dbs[species])):
        return ([], [])

    genes = []
    gene_types = []
    haplotypes = []

    for dataset in datasets:
        session = vdjbase_dbs[species][dataset].get_session()
        g_q = session.query(Gene.name, Gene.type).all()
        genes.extend((res[0] for res in g_q))
        gene_types.extend((res[1] for res in g_q))
        h_q = session.query(HaplotypesFile.by_gene).distinct()
        haplotypes.extend(res[0] for res in h_q)

    genes = sorted(set(genes))
    gene_types = sorted(set(gene_types))
    haplotypes = sorted(set(haplotypes))

    params = [
        {
            "id": "f_pseudo_genes",
            "type": "boolean",
            "label": "Include pseudogenes"
        },
    ]

    params.extend([{
        "id": "f_gene_types",
        "type": "multi_select",
        "label": "Only process selected gene types (leave blank for all)",
        "options": gene_types
    }, {
        "id": "f_genes",
        "type": "multi_select",
        "label": "Only process selected genes (leave blank for all)",
        "options": genes
    }])

    return (params, haplotypes)


# Test if session refers to an AIRR-seq database


def is_session_airrseq(session):
    for species in vdjbase_dbs.keys():
        for dataset in vdjbase_dbs[species].keys():
            if vdjbase_dbs[species][dataset] == session:
                return True


# Apply filter params to a list of samples in the context of a specific dataset
# wanted_genes is returned in the required search order
# f_gene_types, f_genes and f_pseudo_genes are required: a missing one raises BadRequest
# before any query runs (issue #93), rather than dying with an unhandled KeyError


def apply_rep_filter_params(params, sample_list, session):
    required_filter_params = ('f_gene_types', 'f_genes', 'f_pseudo_genes')
    missing_filter_params = [key for key in required_filter_params if key not in params]
    if missing_filter_params:
        raise BadRequest('Missing filter parameters: %s' % ', '.join(missing_filter_params))

    if is_session_airrseq(session):
        gene = Gene
    else:
        gene = GenomicGene

    if 'per_sample' in params:
        sample_list = filter_per_sample(params['per_sample'], sample_list)
    if 'sort_order' in params:
        if params['sort_order'] == 'Alphabetic':
            gq = session.query(gene).order_by(gene.alpha_order)
        else:
            gq = session.query(gene).order_by(gene.locus_order)
    else:
        gq = session.query(gene).order_by(gene.alpha_order)

    if len(params['f_gene_types']) > 0:
        gq = gq.filter(gene.type.in_(params['f_gene_types']))
    if len(params['f_genes']) > 0:
        gq = gq.filter(gene.name.in_(params['f_genes']))
    if not params['f_pseudo_genes']:
        gq = gq.filter(gene.pseudo_gene == 0)
    wanted_genes = gq.all()
    wanted_genes = [g.name for g in wanted_genes]
    return sample_list, wanted_genes


def filter_per_sample(per_sample, sample_list):
    if (per_sample != 'Each sample'):
        pp_list = []
        ids = []
        for (name, genotype, patient_id) in sample_list:
            if patient_id not in ids:
                ids.append(patient_id)
                pp_list.append([name, genotype, patient_id])
        sample_list = pp_list
    return sample_list


def get_order_file(species, dataset, locus_order=True, genomic=False):
    file_name = os.path.join(app.config['OUTPUT_PATH'],
                             '%s_%s_%s_order.tsv' % (species, dataset, 'locus' if locus_order else 'alpha'))

    if genomic:
        session = genomic_dbs[species][dataset].get_session()
        gene = GenomicGene
    else:
        session = vdjbase_dbs[species][dataset].get_session()
        gene = Gene

    if locus_order:
        gene_order = session.query(gene.name).order_by(gene.locus_order).all()
    else:
        gene_order = session.query(gene.name).order_by(gene.alpha_order).all()
    gene_order = [x[0] for x in gene_order]

    with open(file_name, 'w') as fo:
        fo.write('\n'.join(gene_order))

    return file_name


# interleave content from multiple files, or return one of them if they are all the same
def get_multiple_order_file(species, rep_datasets, gen_datasets, locus_order=True):
    gene_order = []
    added = False

    for dataset in rep_datasets:
        added, gene_order = merge_order(added, dataset, gene_order, locus_order, species, False)

    for dataset in gen_datasets:
        added, gene_order = merge_order(added, dataset, gene_order, locus_order, species, True)

    if added:
        file_name = make_output_file('tsv')

        with open(file_name, 'w') as fo:
            fo.write('\n'.join(gene_order))
    else:
        if rep_datasets:
            file_name = get_order_file(species, list(rep_datasets)[0], locus_order, False)
        else:
            print(list(gen_datasets))
            file_name = get_order_file(species, list(gen_datasets)[0], locus_order, True)

    return file_name


def merge_order(added, dataset, gene_order, locus_order, species, genomic):
    with open(get_order_file(species, dataset, locus_order, genomic), 'r') as fi:
        if len(gene_order) == 0:
            gene_order = fi.read().split('\n')
        else:
            this_order = fi.read().split('\n')
            prev = ''

            for gene in this_order:
                if gene not in gene_order:
                    if prev in gene_order:
                        gene_order.insert(gene_order.index(prev), gene)
                    else:
                        gene_order.append(gene)
                    added = True
    return added, gene_order
