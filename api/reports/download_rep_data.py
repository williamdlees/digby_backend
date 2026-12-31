# Download data for rep-seq samples
from Bio import SeqIO
from werkzeug.exceptions import BadRequest
from api.reports.reports import send_report
from api.reports.report_utils import make_output_file, chunk_list
from app import vdjbase_dbs
from db.vdjbase_airr_model import GenoDetection, SeqProtocol, Study, TissuePro, Patient, Sample, DataPro
import csv
import zipfile
import os
from api.vdjbase.vdjbase import VDJBASE_SAMPLE_PATH, find_vdjbase_sequences, \
    sequence_filters, sample_info_filters, find_vdjbase_samples
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

SAMPLE_CHUNKS = 500


def selection_by_dataset(rep_samples):
    """Map each dataset to the sample names ticked within it.

    The download reports are samples-oriented and their choices are queried per dataset, so a selection has to
    travel with the dataset it was resolved from (issue #99).
    """

    samples_by_dataset = {}
    for rep_sample in rep_samples:
        if rep_sample['dataset'] not in samples_by_dataset:
            samples_by_dataset[rep_sample['dataset']] = []
        samples_by_dataset[rep_sample['dataset']].append(rep_sample['sample_name'])
    return samples_by_dataset


def filtered_selection(species, samples_by_dataset, filters):
    """Map each dataset to the ticked names it still yields once the client's `filters` are applied.

    Issue #101: the repertoire metadata and file branches build their own row queries rather than going through a
    finder that applies filters, so the names themselves are resolved here — one call over every dataset, because
    find_vdjbase_samples parses the filters once for all of them. A name the filters drop is absent from its
    dataset's list, and a dataset left with nothing contributes no rows and no files to the export.
    """

    rows = find_vdjbase_samples([Sample.sample_name, Sample.id], species, list(samples_by_dataset.keys()), filters,
                                selected_samples=samples_by_dataset)
    narrowed = {dataset: [] for dataset in samples_by_dataset}
    for row in rows:
        narrowed[row['dataset']].append(row['sample_name'])
    return narrowed


def zipdir(path, ziph, arc_root):
    # ziph is zipfile handle
    for root, dirs, files in os.walk(path):
        for file in files:
            path = os.path.join(root, file)
            ziph.write(path, arcname=path.replace(arc_root, ''))


def run(format, species, genomic_datasets, genomic_samples, rep_datasets, rep_samples, params):
    if len(rep_samples) == 0:
        raise BadRequest('No repertoire-derived genotypes were selected.')

    if 'Sample info' in params['type']:
        samples_by_dataset = selection_by_dataset(rep_samples)
        sample_names_by_dataset = filtered_selection(species, samples_by_dataset, params['filters'])

        attribute_query = []
        headers = []

        for name, filter in sample_info_filters.items():

            if filter['model'] is not None:
                attribute_query.append(filter['field'])
                headers.append(name)

        # Issue #100: the genomic download report declares dataset as a column of its metadata export and
        # fills it from the dataset each row set was queried under. sample_info_filters declares the same
        # entry with no model behind it, so this branch appends the name it already holds rather than
        # querying a column that does not exist on Sample.
        headers.append('dataset')

        rows = []
        for dataset, sample_names in sample_names_by_dataset.items():
            session = vdjbase_dbs[species][dataset].get_session()

            for sample_chunk in chunk_list(sample_names, SAMPLE_CHUNKS):
                results = session.query(*attribute_query)\
                    .join(GenoDetection, GenoDetection.id == Sample.geno_detection_id)\
                    .join(Patient, Patient.id == Sample.patient_id)\
                    .join(SeqProtocol, SeqProtocol.id == Sample.seq_protocol_id)\
                    .join(TissuePro, TissuePro.id == Sample.tissue_pro_id)\
                    .join(DataPro, DataPro.id == Sample.data_pro_id)\
                    .join(Study, Sample.study_id == Study.id)\
                    .filter(Sample.sample_name.in_(sample_chunk)).all()

                rows.extend((row, dataset) for row in results)

        outfile = make_output_file('csv')
        with open(outfile, 'w', newline='', errors='replace') as fo:
            writer = csv.writer(fo, dialect='excel')
            writer.writerow(headers)
            for row, dataset in rows:
                writer.writerow((*row, dataset))

        return send_report(outfile, 'csv', attachment_filename='sample_info.csv')

    elif 'Sample files' in params['type']:
        outfile = make_output_file('zip')
        with zipfile.ZipFile(outfile, 'w', zipfile.ZIP_DEFLATED) as fo:
            samples_by_dataset = selection_by_dataset(rep_samples)
            sample_names_by_dataset = filtered_selection(species, samples_by_dataset, params['filters'])

            added_files = []  # handle multiple samples in same dir etc
            added_dirs = []
            for dataset, sample_names in sample_names_by_dataset.items():
                print('adding dataset')
                session = vdjbase_dbs[species][dataset].get_session()
                for sample_chunk in chunk_list(sample_names, SAMPLE_CHUNKS):
                    sample_list = session.query(Sample.genotype, Sample.igsnper_plot_path).filter(
                        Sample.sample_name.in_(sample_chunk)).all()
                    for p1, p2 in sample_list:
                        if p1 is not None and len(p1) > 0:
                            sample_dir = os.path.join(VDJBASE_SAMPLE_PATH, species, dataset,
                                                      os.path.dirname(p1.replace('samples/', '')))
                            if sample_dir not in added_dirs:
                                zipdir(sample_dir, fo, os.path.join(VDJBASE_SAMPLE_PATH, species))  # sample files
                                added_dirs.append(sample_dir)
                        if p2 is not None and len(p2) > 0:
                            igsnper_path = os.path.join(VDJBASE_SAMPLE_PATH, species, dataset, p2)
                            if igsnper_path not in added_files:
                                fo.write(igsnper_path,
                                         arcname=igsnper_path.replace(os.path.join(VDJBASE_SAMPLE_PATH, species), ''))
                                added_files.append(igsnper_path)

        return send_report(outfile, 'zip', attachment_filename='sample_data.zip')

    elif 'Ungapped' in params['type'] or 'Gapped' in params['type']:
        required_cols = ['name', 'seq', 'dataset']
        seqs, _ = find_sequences(params, rep_samples, species, required_cols)

        recs = []
        for seq in seqs:
            id = '%s|%s|%s' % (seq['name'], species, seq['dataset'])
            recs.append(
                SeqRecord(Seq(seq['seq'] if 'Gapped' in params['type'] else seq['seq'].replace('.', '')),
                          id=id,
                          description=''))

        outfile = make_output_file('fasta')
        SeqIO.write(recs, outfile, "fasta")
        return send_report(outfile, 'fasta', attachment_filename='%s_sequences.fasta' % species)

    elif 'Gene info' in params['type']:
        headers = []
        for name, att_filter in sequence_filters.items():
            if att_filter['model'] is not None:
                headers.append(name)

        headers.append('dataset')
        rows, headers = find_sequences(params, rep_samples, species, headers)

        outfile = make_output_file('csv')
        with open(outfile, 'w', newline='', errors='replace') as fo:
            writer = csv.DictWriter(fo, dialect='excel', fieldnames=headers)
            writer.writeheader()
            for row in rows:
                writer.writerow(row)

        return send_report(outfile, 'csv', attachment_filename='sequence_info.csv')

    raise BadRequest('No output from report')


def find_sequences(params, rep_samples, species, required_cols):
    # because the run api is samples-oriented, we have to do a little work to recover the datasets and the samples
    # within each of them. We don't need the calculated samples. Not ideal, could consider changing the api if we
    # keep bumping in to this
    samples_by_dataset = selection_by_dataset(rep_samples)

    datasets = list(samples_by_dataset.keys())
    rows, headers, alias_dict = find_vdjbase_sequences(species, datasets, required_cols, params['filters'],
                                                       selected_samples=samples_by_dataset)

    for h in headers:
        if h in alias_dict:
            headers[headers.index(h)] = alias_dict[h]

    for row in rows:
        for r in list(row.keys()):
            if r in alias_dict:
                row[alias_dict[r]] = row[r]
                del row[r]

    return rows, headers
