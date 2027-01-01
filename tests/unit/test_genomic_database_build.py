"""Build-time verification for the genomic database pipeline (issue #35).

Ticket 8 of python-314-regression-buildout: identify which builder paths the dependency-upgrade work
touches, and prove with disposable databases built from synthetic filesystem inputs that they select
the right records and commit the right state -- never touching a production database. Every database
below is a SQLite file inside a per-test temporary directory, and every build runs in its own working
directory because db/genomic_maint.create_dataset() takes the dataset root from os.getcwd().

Affected paths, all exercised end to end by this module:

    db/genomic_maint.py -- create_dataset(), the entry point make_genomic_db.py drives. It reads
        dataset.yml from cwd, creates the schema and db.sqlite3 in cwd, records build provenance, then
        imports gene_order.py, every declared reference set, any Reference_assemblies and their
        location BEDs, and each study's MiAIRR metadata with its sample annotation splits. Only
        ImportException is caught there (quirk 1).
    db/genomic_ref.py -- reference FASTA intake with IMGT-style gapping and functionality
        classification through number_v, gene ordering from gene_order.py (including the fallback
        counter for genes absent from LOCUS_ORDER), and allele-alias-set intake. A gene_order.py
        that is present but incomplete is reported as an ImportException naming the missing entry
        (issue #92) instead of escaping as a bare AttributeError.
    db/igenotyper.py -- IGenotyper annotation CSV intake: per-sample record selection and splitting,
        novel allele creation, allele-level feature construction against assembly coordinates, and
        add_feature()'s hashed naming for unlisted subfeatures. A sample whose metadata names no
        reference assembly is skipped cleanly instead of dereferencing the missing assembly (issue #90),
        and a gene the location BEDs do not list is reported rather than raising mid-import.
    db/genomic_db_functions.py -- sequence and feature writers, allele lookup and dedupe, novel-allele
        naming, sample-sequence linking, appearance counting. The Study/Patient/TissuePro/SeqProtocol/
        DataPro find-or-create helpers this build exercises live in db/genomic_maint.py instead.
    db/bed_file.py -- assembly location BED intake: 1-based coordinate conversion plus sense handling,
        grouping by the first column, and '3_'/'5_' renaming of duplicate track entries.
    db/genomic_db.py, db/genomic_airr_model.py -- the schema these writes are asserted against.

External scientific execution: none is required to verify build-time behaviour, and nothing below
mocks one. The reference set, gene ordering and allele aliases are file-based; the only subprocess in
the chain is `git log` inside db/source_details.py, which degrades to empty provenance outside a
checkout (asserted below). create_dataset() never shells out to IGenotyper or Digger -- those programs
produce the annotation CSV this module then parses. Genuine integration execution against real study
data and real genomic programs belongs in a separate integration ticket; no mocked success is offered
as evidence for it.

Approved synthetic dataset (one build per test, unless a scenario needs more than one; every
expectation hand-derived from the source):

    dataset.yml               study SYN_P1 with one IGenotyper annotation file and three metadata rows
                              sharing identical lookup values. 'asm' mode also declares Reference_
                              assemblies ('igh'); 'dummy' mode declares none at all, so create_dataset
                              substitutes a coordinate-less RefSeq named 'dummy'.
    gene_order.py             LOCUS_ORDER=[IGHV3-20, IGHD3-3], ALPHA_ORDER adds IGHV2-7 so the 999
                              fallback is exercised, PSEUDO_GENES=[IGHD3-3]
    reference/IGH_genes.fasta IGHV3-20*01 stored gapped (the ungapped form is what gets stored), plus
                              IGHD3-3*01, IGHJ4*01 and IGHCH: one V entry, one D entry, one J entry and
                              the constant gene, whose name has no asterisk so it is taken whole as the
                              gene name. All four entries are REFERENCE_ENTRIES.
    metadata.csv              three subjects SUB01/SUB02/SUB03 with sex 'FEMALE', synthetic 'T' and
                              JSON ontology columns; lookup values identical across rows
    annotation.csv            one IGenotyper record per gene: four genes under sample S1 (V with a
                              V-SPACER subfeature, D, J, C), a novel V allele for subject SUB02, and a
                              gapped V region for subject SUB03. No record's sample_name equals the
                              generated Sample.sample_id ('SYN_P1_I{n}_S{m}'), so every row lands
                              through the subject-as-sample-name fallback instead of the primary filter.
    REGION.bed SPACER.bed EXON_1.bed GENE.bed   header-free location tracks: read_bed_file passes
                              explicit fieldnames and never skips '#' lines, so every line is a
                              coordinate row, grouped by its first column ('IGH')
    igh.fasta                 assembly sequence, which process_reference_assembly also writes out under
                              samples/ as Human_igh.fasta
    alias_sets/IGHV3/         one FASTA whose entries match stored, ungapped allele sequences

Quirks pinned at reference behaviour. Each is a defect or an ambiguity rather than a contract this
suite may invent around, and each is asserted so that changing it fails here instead of passing
silently in production:

  1. create_dataset() catches only ImportException, so any other exception escapes mid-build, leaving
     whatever earlier commits landed behind and rolling back the sample's own unit of work.
     make_genomic_db.py has no handler either, but what happens next depends on how it escapes: an
     uncaught exception stops there with a half-built db.sqlite3, whereas a caught ImportException makes
     create_dataset print its message and return, so the script carries straight on into build_gff() over
     that same partial database. The escape this suite still pins is add_gene_level_features() raising
     KeyError over a second declared assembly's missing coordinate dict. create_features() used to escape
     the same way for any sample whose metadata names no reference assembly; issue #90 turned that into a
     clean per-sample skip, asserted in GenomicSampleWithoutReferenceAssembly and GenomicDummyReference.
     read_gene_order() used to escape the same way over a present-but-incomplete gene_order.py; issue
     #92 turned that into a reported ImportException, asserted in GenomicBuildFailures.
  2. Each metadata row is processed independently, and each lookup group (TissuePro, SeqProtocol,
     DataPro), each Sample and each Patient commits its own unit of work inside process_study, so an
     invalid later row still leaves earlier subjects and samples stored -- but rows pending in the
     session at the moment of the failure are discarded rather than committed.
  3. Reference-track features are named '<locus><feature-name><gene-suffix>*<sha256[:4]>' from BED
     coordinates converted to 1-based by read_bed_file (+ sense), so the fixture's 6000..7000 lands as
     start 6001 / end 7000. The GENE track emits two rows per gene ('gene' and 'mRNA'), while a
     subfeature track emits one row whose feature_level is 'gene' and whose type is the IMGT name.
  4. Reference_assemblies are processed in the order dataset.yml lists them -- PyYAML writes sorted keys,
     so that is alphabetical rather than author order -- but reference_features is reassigned per
     assembly, so only the last one processed's coordinate dict survives into study processing, and
     gene-level features are then created against it for every declared assembly -- a second
     declaration whose tracks are keyed under its own name therefore kills the build with a KeyError
     instead of reporting that two assemblies disagree.
  5. A gapped V region in an annotation record overwrites Sequence.sequence with the dotted string, so
     stored allele sequence is not always ungapped -- and add_alias_sets can then no longer match it.
  6. Sequence.type is derived from the record name rather than from any declared region: find_type() reads
     name[3] as the gene letter, and update_genomic_ref() then forces every entry of dataset 'IGHC' to
     C-REGION whatever its name says -- so a mislabelled constant sequence is accepted silently.
  7. find_or_create_tissuepro() writes cell_species_label into the cell_species_id column, so the id
     column holds a name.

"""

import contextlib
import csv
import io
import os
import shutil
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import call, patch

import yaml
from sqlalchemy import create_engine, inspect as sa_inspect, text
from sqlalchemy.orm import sessionmaker

# db.genomic_maint and everything it imports load without a Flask application (nothing in that chain
# reads configuration at import time), so unlike tests/unit/test_vdjbase_database_build.py this module
# does not call tests.support.load_app(). If that ever stops being true, add it here as every other
# suite that builds databases does.

from db.genomic_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro
from db.genomic_db import Details, Feature, Gene, RefSeq, SampleSequence, Sequence
import db.genomic_maint

MODE_ASM = 'asm'  # dataset declares Reference_assemblies with location BEDs
MODE_DUMMY = 'dummy'  # no Reference_assemblies: create_dataset substitutes a coordinate-less 'dummy'

PROJECT = 'PRJ-SYNTH-999'
STUDY_NAME = 'SYN_P1'

# --------------------------------------------------------------------------- synthetic sequences ---

V_SEQUENCE = 'CAGTGCAGTGGCCGTCTCCAAGCGCCAGCACCAACTCGAAGTTGCTTTCGTGCCGTGA'
D_SEQUENCE = 'ATCATGCTCAGTTTGTTCTCATTTTTTTGTAAATTTTA'
J_SEQUENCE = 'CCTGCCCTCACAGGGAGCCCAGCAACGGCTCCCTGGA'
C_SEQUENCE = 'GTGGTCCAGAAGACATTGCACAATCCCACAATCTTAGAAGATTTTTCAGGTGCGGTCTC'
SPACER_SEQUENCE = 'GTTCATGAGTTCA'

# IMGT-style gapping: five characters per dot group, so stripping the dots gives back V_SEQUENCE.
GAPPED_V_SEQUENCE = '.'.join(V_SEQUENCE[i:i + 5] for i in range(0, len(V_SEQUENCE), 5))
assert GAPPED_V_SEQUENCE.replace('.', '') == V_SEQUENCE

REFERENCE_ENTRIES = [
    # A gapped V entry: update_genomic_ref stores the ungapped form and keeps the dotted one alongside.
    ('IGHV3-20*01', GAPPED_V_SEQUENCE),
    ('IGHD3-3*01', D_SEQUENCE),
    ('IGHJ4*01', J_SEQUENCE),
    ('IGHCH', C_SEQUENCE),  # no asterisk: the whole record name is taken as the gene name
]

GENE_ORDER_PY = """\
LOCUS_ORDER = ['IGHV3-20', 'IGHD3-3']
ALPHA_ORDER = ['IGHV3-20', 'IGHD3-3', 'IGHV2-7']  # IGHV2-7 exercises the locus_order fallback (999)
PSEUDO_GENES = ['IGHD3-3']
"""


def gene_order_without(name):
    """The approved gene_order.py with the line defining `name` removed: a file that is present but
    incomplete (issue #92). Each of the three module-level names owns its own line, so dropping the
    line whose definition starts with the name leaves the rest of the file untouched."""

    lines = [line for line in GENE_ORDER_PY.splitlines() if not line.startswith(name + ' =')]
    return '\n'.join(lines) + '\n'


# Ontology columns are JSON objects. Every id below carries a colon, because a non-colon-bearing id is
# only warned about -- no assertion here depends on that warning firing.
SPECIES_ONTOLOGY = '{"id": "http://purl.obolibrary.org/obo/NCBITaxon_9606", "label": "Homo sapiens"}'
STUDY_TYPE_ONTOLOGY = '{"id": "obo:SO_0001369", "label": "longitudinal study"}'
AGE_UNIT_ONTOLOGY = '{"id": "obo:UO_0000132", "label": "year"}'
TISSUE_ONTOLOGY = '{"id": "obo:UBERON_0004520", "label": "blood"}'
CELL_SPECIES_ONTOLOGY = '{"id": "obo:OAE_0000066", "label": "Homo sapiens"}'

# The metadata column set, in production's required-field order per group plus the optional columns this
# fixture reads. check_required_fields() is what would reject a row missing any of them.
METADATA_COLS = [
    'study_id', 'accession_reference', 'study_title', 'study_description', 'study_type',
    'inclusion_exclusion_criteria', 'grants', 'study_contact', 'collected_by', 'lab_name',
    'lab_address', 'submitted_by', 'pub_ids', 'keywords_study',
    'subject_id', 'synthetic', 'species', 'sex', 'age_min', 'age_max', 'age_unit', 'age_event',
    'ancestry_population', 'ethnicity', 'race', 'strain_name', 'linked_subjects', 'link_type',
    'study_group_description', 'disease_diagnosis', 'disease_length', 'disease_stage',
    'prior_therapies', 'immunogen', 'intervention', 'medical_history',
    'sample_id', 'sample_type', 'anatomic_site', 'disease_state_sample',
    'collection_time_point_relative', 'collection_time_point_relative_unit',
    'collection_time_point_reference', 'biomaterial_provider', 'reference_assembly',
    'tissue_processing', 'tissue', 'cell_subset', 'cell_phenotype', 'cell_species', 'single_cell',
    'cell_number', 'cells_per_reaction', 'cell_storage', 'cell_quality', 'cell_isolation',
    'cell_processing_protocol',
    'template_class', 'template_quality', 'template_amount', 'template_amount_unit',
    'library_generation_method', 'library_generation_protocol', 'library_generation_kit_version',
    'complete_sequences', 'physical_linkage', 'pcr_target_locus',
    'forward_pcr_primer_target_location', 'reverse_pcr_primer_target_location', 'sequencing_run_id',
    'total_reads_passing_qc_filter', 'sequencing_platform', 'sequencing_facility',
    'sequencing_run_date', 'sequencing_kit', 'read_length', 'paired_read_length',
    'sequencing_data_id', 'primary_annotation', 'file_type', 'filename', 'read_direction',
    'paired_filename', 'paired_read_direction', 'software_versions', 'paired_reads_assembly',
    'quality_thresholds', 'primer_match_cutoffs', 'collapsing_method',
    'data_processing_protocols', 'germline_database', 'data_processing_files',
    'analysis_provenance_id',
]

ANNOT_COLS = ['sample_name', 'subject', 'project', 'vdjbase_allele', 'gene',
              'V-REGION', 'V-REGION-GAPPED', 'D-REGION', 'J-REGION', 'C-REGION',
              'V-REGION_CIGAR', 'D-REGION_CIGAR', 'J-REGION_CIGAR', 'C-REGION_CIGAR',
              'V-SPACER', 'V-SPACER_CIGAR', 'haplotype', 'notes']

SUBJECT_COLUMN = ANNOT_COLS.index('subject')


def metadata_rows(reference_assembly):
    """Three MiAIRR metadata rows: one Study, three Patients, and lookup values shared by all three."""

    rows = []
    for subject_id, sample_id in [('SUB01', 'S1'), ('SUB02', 'S2'), ('SUB03', 'S3')]:
        row = {column: '' for column in METADATA_COLS}
        row.update({
            # Study group fields are only consumed from the first metadata row
            'study_id': PROJECT, 'accession_reference': PROJECT,
            'study_title': 'Synthetic genomic study', 'study_description': 'tiny synthetic study',
            'study_type': STUDY_TYPE_ONTOLOGY, 'study_contact': 'lab@example.org',
            'collected_by': 'Lab Technician', 'lab_name': 'Synthetic Laboratory',
            'submitted_by': 'Dr Synth', 'pub_ids': 'doi.example/synthetic-1',
            'keywords_study': '["IGH","synthetic"]',
            # Patient group: sex is normalised to 'female'/'male', and synthetic comes from the first 'F'
            # in the upper-cased value, so it is a substring test rather than an exact match ('T' has none)
            'subject_id': subject_id, 'synthetic': 'T', 'species': SPECIES_ONTOLOGY, 'sex': 'FEMALE',
            'age_min': '40', 'age_max': '55.5', 'age_unit': AGE_UNIT_ONTOLOGY,
            # Sample group; the lookup fields below are identical across rows, so exactly one row of each
            # lookup type is created for all three samples
            'sample_id': sample_id, 'sample_type': 'blood', 'anatomic_site': 'PBMC',
            'disease_state_sample': 'healthy', 'reference_assembly': reference_assembly,
            'tissue_processing': 'TP1', 'tissue': TISSUE_ONTOLOGY, 'cell_species': CELL_SPECIES_ONTOLOGY,
            'template_class': 'antibody IgHDJ', 'library_generation_method': '5R PCR',
            'sequencing_platform': 'Illumina MiSeq', 'read_length': '286',
            'sequencing_data_id': 'DP1', 'primary_annotation': 'IGenotyper',
        })
        rows.append(row)
    return rows


def annotation_row(subject, allele, gene, region_column, sequence, cigar, spacer=''):
    """One IGenotyper record: one region of one gene, never all four genes at once.

    The CSV's sample_name column carries the subject accession (IGenotyper's own convention), which is
    what process_genomic_record falls back to matching on -- it never equals a generated Sample.sample_id."""

    values = {column: '' for column in ANNOT_COLS}
    values.update({'sample_name': subject, 'subject': subject, 'project': PROJECT,
                   'vdjbase_allele': allele, 'gene': gene, region_column: sequence,
                   region_column + '_CIGAR': cigar, 'haplotype': 'h=0'})
    if spacer:
        values.update({'V-SPACER': spacer, 'V-SPACER_CIGAR': '%dM' % len(spacer)})
    if region_column == 'V-REGION':
        # process_row reads the gapped V region whenever it has to create a novel V allele
        values['V-REGION-GAPPED'] = GAPPED_V_SEQUENCE
    return [values[column] for column in ANNOT_COLS]


def annotation_rows(mode):
    """The rows this dataset's annotation.csv contains: one record per gene."""

    rows = [
        # Sample S1: four genes, one of them carrying a V-SPACER subfeature.
        annotation_row('SUB01', 'IGHV3-20*01', 'IGHV3-20', 'V-REGION', V_SEQUENCE, '86M', SPACER_SEQUENCE),
        annotation_row('SUB01', 'IGHD3-3*01', 'IGHD3-3', 'D-REGION', D_SEQUENCE, '30M'),
        annotation_row('SUB01', 'IGHJ4*01', 'IGHJ4', 'J-REGION', J_SEQUENCE, '49M'),
        # A novel V allele under a gene known only to gene_order.py.
        annotation_row('SUB02', 'IGHV2-7*XNEW', 'IGHV2-7', 'V-REGION', V_SEQUENCE, '86M'),
        # A gapped V region, which create_features writes back onto the stored Sequence row.
        annotation_row('SUB03', 'IGHV3-20*DOTTED', 'IGHV3-20', 'V-REGION', GAPPED_V_SEQUENCE, '86M'),
    ]
    if mode == MODE_ASM:
        # Only the assembly-mode dataset carries a constant-region record by default; the no-assembly
        # case is covered by test_constant_region_record_without_an_assembly_is_skipped_cleanly, which
        # appends one to a dummy-mode build.
        rows.append(annotation_row('SUB01', 'IGHCH', 'IGHCH', 'C-REGION', C_SEQUENCE, '75M'))
    return rows


def records_for_subject(rows, subject_id):
    """The annotation rows whose `subject` column is subject_id."""

    return [row for row in rows if row[SUBJECT_COLUMN] == subject_id]


def bed_tracks():
    """(file name, first column, [(gene, start, end)]) for the location tracks.

    No header and no '#' comment lines: read_bed_file passes explicit fieldnames, so every line is
    parsed as a coordinate row and grouped by its first column. Coordinates are 0-based here
    and become 1-based downstream."""

    # read_bed_files keys tracks by the first column value, so each track is filed under the name the
    # assembly is declared with -- that key is what reference_features and gene lookups both use. A file
    # holds one entry per gene (read_bed_file groups by the first column, and a duplicated gene+feature
    # pair gets renamed to '3_'/'5_' variants), so IGHV2-7 -- whose novel allele S2 calls -- is listed
    # here too; without it create_features' V branch reports the gene as having no coordinates and
    # stores the feature at zero instead of real positions (issue #90).
    return [
        ('REGION.bed', 'igh', [('IGHV3-20', 100, 290), ('IGHV2-7', 500, 690)]),
        ('SPACER.bed', 'igh', [('IGHV3-20', 400, 500)]),
        ('EXON_1.bed', 'igh', [('IGHD3-3', 800, 900), ('IGHJ4', 3000, 3100)]),
        ('GENE.bed', 'igh', [('IGHCH', 6000, 7000)]),
    ]


def second_assembly_tracks():
    """A second declared assembly's tracks, keyed under its own name so quirk 4 can be observed."""

    return [
        ('ighB_REGION.bed', 'IGHB', [('IGHV3-20', 1100, 1290)]),
        ('ighB_SPACER.bed', 'IGHB', [('IGHV3-20', 1400, 1500)]),
        ('ighB_EXON_1.bed', 'IGHB', [('IGHD3-3', 1800, 1900)]),
        ('ighB_GENE.bed', 'IGHB', [('IGHCH', 7000, 8000)]),
    ]


def write_file(path, content):
    directory = os.path.dirname(path)
    if directory:
        os.makedirs(directory, exist_ok=True)
    with open(path, 'w', encoding='utf-8') as fh:
        fh.write(content)


def write_bed_file(root, name, first_column, rows):
    with open(os.path.join(root, name), 'w', encoding='utf-8') as fh:
        writer = csv.writer(fh, delimiter='\t')
        for gene, start, end in rows:
            writer.writerow([first_column, start, end, gene])


def write_annotation_csv(root, rows):
    with open(os.path.join(root, 'annotation.csv'), 'w', newline='', encoding='utf-8') as fh:
        writer = csv.writer(fh)
        writer.writerow(ANNOT_COLS)
        for row in rows:
            writer.writerow(row)


def read_split_annotation(path):
    """The vdjbase_allele values of a per-sample CSV process_genomic_record wrote."""

    with open(path, newline='', encoding='utf-8') as fh:
        reader = csv.DictReader(fh)
        return sorted(row['vdjbase_allele'] for row in reader if row['vdjbase_allele'])


def read_annotation_records(path):
    with open(path, newline='', encoding='utf-8') as fh:
        return list(csv.DictReader(fh))


def sample_annotation_path(root, sample):
    """Absolute path of the per-sample annotation CSV a Sample's annotation_path points at.

    Returns None when Sample.annotation_path is empty, which is the value create_dataset seeds a Sample
    with before its annotation file has been processed.

    create_dataset stores that value relative to the dataset root ('SYN_P1/<name>/<file>.csv', or
    'SYN_P1/missing.html' when the annotation file held nothing for this sample) while process_genomic_record
    writes the file under samples/<study>/, so 'samples' has to be put back before anything can be read."""

    if not sample.annotation_path:
        return None
    return os.path.join(root, 'samples', *sample.annotation_path.split('/'))


def sample_annotation_alleles(root, sample):
    """The vdjbase_allele values of the per-sample CSV this Sample's annotation_path points at."""

    path = sample_annotation_path(root, sample)
    if path is None or not os.path.isfile(path):
        return []
    return sorted(read_split_annotation(path))


def annotation_file_exists(root, sample):
    """Whether the file a Sample's stored annotation_path points at is actually on disk."""

    path = sample_annotation_path(root, sample)
    return path is not None and os.path.isfile(path)


def drop_metadata_columns(root, columns):
    """Rewrite metadata.csv with the named columns removed from the header and from every row.

    Popping a value is not enough: DictWriter puts the field back with an empty value, so the column
    still exists and check_required_fields() never sees it missing."""
    path = os.path.join(root, 'metadata.csv')
    with open(path, newline='', encoding='utf-8') as fh:
        reader = csv.DictReader(fh)
        rows = [dict(row) for row in reader]
    kept_columns = [column for column in METADATA_COLS if column not in columns]

    with open(path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, fieldnames=kept_columns)
        writer.writeheader()
        for row in rows:
            writer.writerow({column: value for column, value in row.items() if column in kept_columns})


def write_input_tree(root, mode=MODE_ASM, metadata_mutate=None, dataset_mutate=None,
                     reference_extra_entries=(), extra_assembly=False, annotation_records=None):
    """Write the synthetic dataset tree under root and return its key paths.

    Every mutation is applied to what gets written, not to what a build sees, so all variants go
    through the same assembly code path and their differences stay in one place:

        metadata_mutate(rows)   mutate the parsed metadata row list in place
        dataset_mutate(dataset) mutate the parsed dataset.yml mapping in place
        reference_extra_entries extra (name, sequence) entries appended to the reference FASTA
        extra_assembly          a second declared assembly 'IGHB' with its own FASTA and BEDs
        annotation_records      rows for annotation.csv; defaults to annotation_rows(mode), so a test
                                can hand in a dataset whose annotation file differs while every other
                                input stays identical

    The returned namespace names the paths tests assert on; nothing else reads these files."""

    write_file(os.path.join(root, 'gene_order.py'), GENE_ORDER_PY)
    fasta_entries = list(REFERENCE_ENTRIES) + list(reference_extra_entries)
    write_file(os.path.join(root, 'reference', 'IGH_genes.fasta'),
               ''.join('>%s\n%s\n' % (name, sequence) for name, sequence in fasta_entries))

    metadata_path = os.path.join(root, 'metadata.csv')
    rows = metadata_rows('igh' if mode == MODE_ASM else '')
    if metadata_mutate:
        metadata_mutate(rows)
    with open(metadata_path, 'w', newline='', encoding='utf-8') as fh:
        writer = csv.DictWriter(fh, METADATA_COLS)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)

    if annotation_records is None:
        annotation_records = annotation_rows(mode)
    write_annotation_csv(root, annotation_records)

    # One alias-set subdirectory; both entries match sequences stored (ungapped) by the reference set.
    os.makedirs(os.path.join(root, 'alias_sets', 'IGHV3'), exist_ok=True)
    write_file(os.path.join(root, 'alias_sets', 'IGHV3', 'IGHV3.fasta'),
               '>IGHV3-20*A\n%s\n>IGHJ4*B\n%s\n' % (V_SEQUENCE, J_SEQUENCE))

    dataset = {'Reference_set_version': '1.0', 'Reference_sets': ['reference/IGH_genes.fasta'],
               'Studies': {STUDY_NAME: {'accession_reference': PROJECT, 'annotation_file': 'annotation.csv',
                                        'annotation_method': 'IGenotyper',
                                        'annotation_reference': 'doi.example/synthetic',
                                        'bam_dir': '', 'metadata_file': 'metadata.csv'}}}

    declared_assemblies = {}

    if mode == MODE_ASM or extra_assembly:
        for name, first_column, track_rows in bed_tracks():
            write_bed_file(root, name, first_column, track_rows)
        write_file(os.path.join(root, 'igh.fasta'), '>igh\n' + ('ATCG' * 30) + '\n')
        declared_assemblies['igh'] = {
            'name': 'igh', 'sequence_file': 'igh.fasta',
            'locations': ['REGION.bed', 'SPACER.bed', 'EXON_1.bed', 'GENE.bed'],
            'chromosome': 'chr12', 'start': 1, 'end': 134008940, 'sense': '+', 'reference': 'GRCh38',
        }

    if extra_assembly:
        for name, first_column, track_rows in second_assembly_tracks():
            write_bed_file(root, name, first_column, track_rows)
        write_file(os.path.join(root, 'IGHB.fasta'), '>IGHB\n' + ('GGGC' * 30) + '\n')
        declared_assemblies['IGHB'] = {
            'name': 'IGHB', 'sequence_file': 'IGHB.fasta',
            'locations': ['ighB_REGION.bed', 'ighB_SPACER.bed', 'ighB_EXON_1.bed', 'ighB_GENE.bed'],
            'chromosome': 'chrX', 'start': 1, 'end': 150000000, 'sense': '+', 'reference': 'GRCh38p1',
        }

    # A dataset with no Reference_assemblies key is what selects the dummy reference path.
    if declared_assemblies:
        dataset['Reference_assemblies'] = declared_assemblies

    if dataset_mutate:
        dataset_mutate(dataset)

    write_file(os.path.join(root, 'dataset.yml'), yaml.dump(dataset, default_flow_style=False))

    return SimpleNamespace(root=root, mode=mode, work_dir=root, gene_order_path=os.path.join(root, 'gene_order.py'),
                           reference_fasta_path=os.path.join(root, 'reference', 'IGH_genes.fasta'),
                           metadata_path=metadata_path, annotation_path=os.path.join(root, 'annotation.csv'),
                           dataset_yml=os.path.join(root, 'dataset.yml'), samples_dir=os.path.join(root, 'samples'),
                           study_samples_dir=os.path.join(root, 'samples', STUDY_NAME),
                           database_path=os.path.join(root, 'db.sqlite3'))


# --------------------------------------------------------------------------- build harness -------

class GenomicBuildCase(unittest.TestCase):
    """Base class: each test builds its own disposable genomic database from the synthetic tree."""

    MODE = MODE_ASM  # subclasses override to exercise the no-Reference_assemblies branch

    def setUp(self):
        self._tmp_root = tempfile.mkdtemp(prefix='digby-issue35-')
        self.addCleanup(shutil.rmtree, self._tmp_root)

    def build(self, mode=None, metadata_mutate=None, dataset_mutate=None, reference_extra_entries=(),
              extra_assembly=False, root=None, rows_override=None, prepare=None):
        """Build the database and return the outcome instead of raising.

        `ok` is True when create_dataset returned normally; otherwise `error` holds (exception type,
        message) for whatever escaped it (quirk 1). `output` is everything the build printed to stdout.

          mode                     'asm' or 'dummy'; defaults to this class's MODE
          metadata_mutate/dataset_mutate   mutate the parsed rows before they are written
          rows_override        callable(mode) -> rows; the rows written to annotation.csv in place of
                                   annotation_rows(mode), so a test can describe a dataset whose
                                   annotation file differs while every other input stays identical
          prepare(root, tree)      mutate the written tree just before the build (adding or removing a
                                   file that create_dataset itself would not write)
          root                     dataset directory to build into; defaults to this test's temporary root"""

        target = root or self._tmp_root
        mode = mode or self.MODE
        if rows_override:
            annotation_records = list(rows_override(mode))
        else:
            annotation_records = annotation_rows(mode)

        tree = write_input_tree(target, mode, metadata_mutate=metadata_mutate,
                                dataset_mutate=dataset_mutate, reference_extra_entries=reference_extra_entries,
                                extra_assembly=extra_assembly, annotation_records=annotation_records)

        if prepare:
            prepare(target, tree)

        output = io.StringIO()
        error = None
        previous_cwd = os.getcwd()
        try:
            # cwd is the dataset root, so db.sqlite3, samples/, gene_order.py and the location BEDs all stay
            # inside this tree -- and no production database is opened anywhere in the chain.
            with contextlib.redirect_stdout(output):
                try:
                    os.chdir(tree.work_dir)
                    db.genomic_maint.create_dataset('Human', 'IGH')
                finally:
                    os.chdir(previous_cwd)
        except Exception as exc:  # anything create_dataset does not catch (quirk 1)
            error = (type(exc).__name__, str(exc))

        return SimpleNamespace(tree=tree, ok=error is None, error=error, output=output.getvalue())

    def open_reader(self, result):
        """Re-open the build's database through a fresh engine and session: only committed rows show."""

        engine = create_engine('sqlite:///' + os.path.join(result.tree.root, 'db.sqlite3'))
        session = sessionmaker(bind=engine)()
        self.addCleanup(engine.dispose)
        self.addCleanup(session.close)
        return session

    @staticmethod
    def data_row_counts(session):
        """Non-empty row counts per table, derived from reflection so a new table cannot slip past."""

        counts = {}
        # Table names come from reflection over this build's own engine, not from any input data, so
        # interpolating them into the statement below is safe.
        for table in sorted(sa_inspect(session.bind).get_table_names()):
            count = session.execute(text('SELECT COUNT(*) FROM %s' % table)).scalar()
            if count:
                counts[table] = count
        return counts

    def assertEscaped(self, result, exception_type=None, message_part=None):
        """Assert a build aborted with an exception create_dataset does not catch (quirk 1)."""

        self.assertFalse(result.ok)
        self.assertIsNotNone(result.error, 'the build should have escaped ImportException handling')
        name, message = result.error
        if exception_type:
            self.assertEqual(name, exception_type, 'build escaped %s where the test asserts %s' % (name, exception_type))
        if message_part:
            self.assertIn(message_part, message)
        return message

    def assertImportFailure(self, result, message_part):
        """Assert a build that create_dataset caught as an ImportException and swallowed."""

        self.assertTrue(result.ok, 'build escaped rather than raising ImportException')
        self.assertIn(message_part, result.output)

    def assertRowCounts(self, session, expected):
        """Assert the exact set of tables this dataset selects, each with its derived row count."""

        counts = self.data_row_counts(session)
        self.assertEqual(sorted(counts), sorted(expected), 'unexpected tables were written')
        for table, count in sorted(expected.items()):
            self.assertEqual(counts[table], count, '%s holds %d rows where this dataset selects %d'
                             % (table, counts[table], count))


# Row counts for one build of the approved dataset, derived from create_dataset's commit order:
#   gene 5           = IGHV3-20/IGHD3-3/IGHV2-7 from gene_order.py plus IGHJ4 and IGHCH from the FASTA
#                     (update_genomic_ref skips genes gene_order.py already stored)
#   sequence 7       = four reference alleles + novel IGHV2-7*XNEW + gapped-allele IGHV3-20*DOTTED plus
#                     add_feature()'s hashed Sequence for the V-SPACER subfeature ('IGHV3-20*6457')
#   feature 14       = seven gene-level ones from location BEDs (IGHCH's GENE track emits two rows) +
#                     seven allele-level ones, one per Sequence above
#   sample_sequence 7 = S1 {V-REGION, V-SPACER, D, J, C} five links plus one link each for S2 and S3
#   sequence_feature 7 = one link per Sequence; gene-level features hang off ref_seq only, not any Sequence
LOOKUP_ROWS_WITHOUT_A_SAMPLE = {
    # A metadata row rejected before create_sample finished: the reference intake plus that row's committed
    # Study, Patient and lookups. No Sample, so no allele links either.
    'data_pro': 1, 'details': 1, 'feature': 7, 'gene': 5, 'patient': 1, 'ref_seq': 1,
    'seq_protocol': 1, 'sequence': 4, 'study': 1, 'tissue_pro': 1,
}

# What a build leaves behind when its very first metadata row is rejected before any MiAIRR helper runs: the
# reference state create_dataset committed, and nothing else.
# Gene-level Feature rows add_gene_level_features writes for this fixture's one declared assembly: the
# C-gene constant, listed twice because the GENE track emits a row per feature type, plus five region
# subfeatures. The duplicate matters -- see
# test_reference_assembly_produces_gene_level_features_from_bed_coordinates.
GENE_LEVEL_FEATURE_ROWS = ('IGHCH', 'IGHCH', 'IGHDRegionD3-3*b855', 'IGHJRegionJ4*b855', 'IGHVRegionV2-7*b855',
                           'IGHVRegionV3-20*b855', 'IGHVSpacerV3-20*b855')

REFERENCE_ONLY_ROW_COUNTS = {'details': 1, 'feature': 7, 'gene': 5, 'ref_seq': 1, 'sequence': 4}

ASM_EXPECTED_ROW_COUNTS = {
    'allele_aliases': 1, 'data_pro': 1, 'details': 1, 'feature': 14, 'gene': 5,
    'patient': 3, 'ref_seq': 1, 'sample': 3, 'sample_sequence': 7,
    'seq_protocol': 1, 'sequence': 7, 'sequence_feature': 7, 'study': 1, 'tissue_pro': 1,
}

# Every sample in this build names no reference assembly -- the metadata rows leave reference_assembly
# empty, so create_sample resolves no RefSeq for any of them -- and create_features() skips each sample
# cleanly (issue #90): add_gene_level_features never runs either, so no gene-level feature exists, and
# with no allele-level feature no sequence-feature link survives. What remains is the reference state
# plus what process_row() stores and links for the samples themselves: S1 {V-REGION, D, J} and one
# novel V each for S2 and S3, six Sequences in all -- the hashed V-SPACER Sequence is gone with the
# skipped feature work -- and five sample-sequence links. calculate_appearances still runs over what
# committed. The constant-region record only exists in assembly mode, so S1's split file holds three
# alleles here.
DUMMY_EXPECTED_ROW_COUNTS = {
    'allele_aliases': 1, 'data_pro': 1, 'details': 1, 'gene': 5,
    'patient': 3, 'ref_seq': 1, 'sample': 3, 'sample_sequence': 5,
    'seq_protocol': 1, 'sequence': 6, 'study': 1, 'tissue_pro': 1,
}


# --------------------------------------------------------------------------- happy path ----------

class GenomicHappyPath(GenomicBuildCase):
    """One build of the assembly-mode dataset in setUp, then one assertion slice per test."""

    def setUp(self):
        super().setUp()
        self.result = self.build(mode=MODE_ASM)

    def test_build_completes_and_writes_its_database_in_the_dataset_root(self):
        self.assertTrue(self.result.ok, 'build did not complete: %s' % (self.result.error,))
        self.assertTrue(os.path.isfile(self.result.tree.database_path), 'no database in the dataset root')
        self.assertIn('Processed reference set reference/IGH_genes.fasta for species Human dataset IGH',
                      self.result.output)
        # process_reference_assembly writes the assembly sequence out under samples/ as well
        self.assertTrue(os.path.isfile(os.path.join(self.result.tree.samples_dir, 'Human_igh.fasta')))

    def test_details_row_identifies_the_build_without_git_provenance(self):
        details = self.open_reader(self.result).query(Details).one()
        self.assertEqual((details.dbtype, details.species, details.locus), ('genomic', 'Human', 'IGH'))
        self.assertTrue(details.created_on is not None)
        self.assertEqual(details.created_by, 'digby_backend')
        # db/source_details.py reads `git log` through a shell, so outside a checkout provenance is empty
        self.assertFalse(details.software_commit_id, 'software_commit_id should be empty here: %r'
                         % (details.software_commit_id,))
        self.assertFalse(details.software_branch, 'software_branch should be empty here: %r'
                         % (details.software_branch,))

    def test_reference_set_alleles_are_imported_with_ordering_and_functionality(self):
        session = self.open_reader(self.result)
        sequences = {sequence.name: sequence for sequence in session.query(Sequence).all()}
        genes = {gene.name: gene for gene in session.query(Gene).all()}

        v_allele = sequences['IGHV3-20*01']
        self.assertEqual(v_allele.sequence, V_SEQUENCE)  # the ungapped form is what gets stored
        self.assertEqual(v_allele.gapped_sequence, GAPPED_V_SEQUENCE)
        self.assertFalse(v_allele.novel)
        # quirk: functionality is decided from number_v's note on the gapped V sequence, and this one
        # trips a truncation check rather than finding a stop codon -- so a reference V allele lands as
        # 'ORF' with the reason kept in notes. Novel alleles under known genes are 'Functional'.
        self.assertEqual(v_allele.functional, 'ORF')
        self.assertIn('truncated', v_allele.notes)
        self.assertEqual(v_allele.type, 'V-REGION')

        d_allele = sequences['IGHD3-3*01']
        j_allele = sequences['IGHJ4*01']
        self.assertEqual((d_allele.sequence, d_allele.type), (D_SEQUENCE, 'D-REGION'))
        self.assertEqual((j_allele.sequence, j_allele.type), (J_SEQUENCE, 'J-REGION'))
        self.assertEqual(d_allele.functional, 'Functional')

        # quirk 6: find_type reads name[3] as the gene letter, so the constant gene is typed 'C-REGION' only
        # because of how its name happens to be laid out -- nothing validates that against the record
        self.assertEqual(sequences['IGHCH'].type, 'C-REGION')
        self.assertFalse(sequences['IGHCH'].novel)

        v_gene = genes['IGHV3-20']
        d_gene = genes['IGHD3-3']
        novel_only_gene = genes['IGHV2-7']  # never present in the reference FASTA, only in gene_order.py
        self.assertEqual((v_gene.locus_order, v_gene.alpha_order), (0, 0))
        self.assertEqual((d_gene.locus_order, d_gene.pseudo_gene), (1, True))
        self.assertFalse(v_gene.pseudo_gene)
        self.assertEqual(novel_only_gene.locus_order, 999)  # absent from LOCUS_ORDER -> fallback counter
        self.assertEqual(novel_only_gene.alpha_order, 2)
        self.assertEqual(v_gene.family, '3')  # gene[4:].split('-')[0]

    def test_miaire_metadata_is_normalised_into_study_patient_and_sample_rows(self):
        session = self.open_reader(self.result)

        study = session.query(Study).one()
        self.assertEqual((study.study_id, study.study_name, study.accession_reference),
                         (PROJECT, STUDY_NAME, PROJECT))
        self.assertEqual(study.keywords_study, 'IGH, synthetic')  # JSON list joined with ', ')
        self.assertEqual((study.study_type_id, study.study_type_label), ('obo:SO_0001369', 'longitudinal study'))
        self.assertEqual((study.num_subjects, study.num_samples), (0, 0))  # never populated here

        patients = {patient.subject_id: patient for patient in session.query(Patient).all()}
        self.assertEqual(sorted(patients), ['SUB01', 'SUB02', 'SUB03'])
        for subject_id, patient in sorted(patients.items()):
            self.assertEqual(patient.sex, 'female')  # 'FEMALE' normalised to lower case
            self.assertFalse(patient.synthetic)  # create_subject looks for the substring 'F', and 'T' has none
            self.assertEqual((patient.species_id, patient.species_label),
                             ('http://purl.obolibrary.org/obo/NCBITaxon_9606', 'Homo sapiens'))
            self.assertEqual((patient.age_min, patient.age_max), (40.0, 55.5))
            self.assertEqual(patient.age_unit_id, 'obo:UO_0000132')
            # process_study names the patient <study>_I<n>, where n counts new subjects in metadata order --
            # not derived from the accession suffix, and never incremented for a subject seen twice
            self.assertEqual(patient.patient_name, 'SYN_P1_I%d' % int(subject_id[3:]))

        samples = session.query(Sample).order_by(Sample.sample_id).all()
        self.assertEqual([sample.sample_id for sample in samples], ['S1', 'S2', 'S3'])
        # The per-subject sample counter is a dict keyed by subject, so with one row per subject every
        # sample is named _S1 -- the index that would make it _S2/_S3 never increments.
        self.assertEqual([sample.sample_name for sample in samples],
                         ['SYN_P1_I1_S1', 'SYN_P1_I2_S1', 'SYN_P1_I3_S1'])
        for sample in samples:
            self.assertEqual(sample.sample_type, 'blood')
            # reference_assembly is a plain string column; the relationship back to RefSeq is ref_seq
            self.assertEqual((sample.reference_assembly, sample.ref_seq.name), ('igh', 'igh'))
            self.assertEqual(sample.annotation_method, 'IGenotyper')
            self.assertEqual(sample.annotation_reference, 'doi.example/synthetic')

    def test_shared_lookup_values_reuse_one_row_of_each_type(self):
        session = self.open_reader(self.result)
        tissuepro = session.query(TissuePro).one()
        seqprotocol = session.query(SeqProtocol).one()
        datapro = session.query(DataPro).one()

        # Identical lookup values across all three metadata rows produce exactly one row of each type, and
        # every sample points at those same objects
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}
        self.assertEqual({sample.tissue_pro_id for sample in samples.values()}, {tissuepro.id})
        self.assertEqual({sample.seq_protocol_id for sample in samples.values()}, {seqprotocol.id})
        self.assertEqual({sample.data_pro_id for sample in samples.values()}, {datapro.id})

        # quirk 7: find_or_create_tissuepro writes the label into the id column, so cell_species_id
        # reads as a name; tissue is never carried onto the row at all, only its label and processing ID
        self.assertEqual((tissuepro.cell_species_id, tissuepro.cell_species_label), ('Homo sapiens', 'Homo sapiens'))
        self.assertEqual((tissuepro.tissue_label, tissuepro.tissue_processing), ('blood', 'TP1'))
        self.assertEqual((seqprotocol.template_amount_unit_id, seqprotocol.template_amount_unit_label), (None, None))
        self.assertEqual(seqprotocol.sequencing_platform, 'Illumina MiSeq')
        self.assertEqual(seqprotocol.library_generation_method, '5R PCR')
        self.assertEqual(datapro.primary_annotation, 'IGenotyper')

    def test_novel_allele_under_a_known_gene_is_created_and_linked_to_the_sample(self):
        session = self.open_reader(self.result)
        sequences = {sequence.name: sequence for sequence in session.query(Sequence).all()}
        novel_allele = sequences['IGHV2-7*XNEW']

        self.assertTrue(novel_allele.novel)  # IGenotyper called an allele the reference set does not hold
        self.assertEqual((novel_allele.type, novel_allele.gene.name), ('V-REGION', 'IGHV2-7'))
        self.assertFalse(novel_allele.sequence.count('.'))

        links = {link.sequence.name: link for link in session.query(SampleSequence).all()}
        self.assertIn('IGHV2-7*XNEW', links)
        self.assertEqual(links['IGHV2-7*XNEW'].haplo_count, 1)
        # SampleSequence.haplotype is a String column, so the int haplotype 0 persists as '0'
        self.assertEqual(links['IGHV2-7*XNEW'].haplotype, '0')
        self.assertEqual(novel_allele.appearances, 1)  # one subject carries it

    def test_gapped_v_region_overwrites_the_stored_allele_sequence(self):
        session = self.open_reader(self.result)
        sequences = {sequence.name: sequence for sequence in session.query(Sequence).all()}

        dotted = sequences['IGHV3-20*DOTTED']  # quirk 5: create_features writes row['V-REGION'] back
        self.assertTrue(dotted.novel)
        self.assertIn('.', dotted.sequence, 'the gapped V region should have been stored as reported')
        self.assertEqual(dotted.gapped_sequence, GAPPED_V_SEQUENCE)

        # the same sequence is still stored ungapped on the reference allele, so both forms coexist
        self.assertFalse(sequences['IGHV3-20*01'].sequence.count('.'))

    def test_annotation_records_are_split_per_sample(self):
        session = self.open_reader(self.result)
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}

        expected_records = {'S1': ['IGHCH', 'IGHD3-3*01', 'IGHJ4*01', 'IGHV3-20*01'],
                            'S2': ['IGHV2-7*XNEW'],
                            'S3': ['IGHV3-20*DOTTED']}
        for sample_id, expected_alleles in sorted(expected_records.items()):
            reported = sample_annotation_alleles(self.result.tree.root, samples[sample_id])
            self.assertEqual(reported, expected_alleles,
                             'sample %s should hold only its own records: got %r' % (sample_id, reported))

    def test_reference_assembly_produces_gene_level_features_from_bed_coordinates(self):
        session = self.open_reader(self.result)
        gene_features = session.query(Feature).filter_by(feature_level='gene').all()

        # Rows, not a name-keyed dict: the GENE track names IGHCH twice and a dict would hide that
        self.assertEqual(sorted((feature.name for feature in gene_features)), sorted(GENE_LEVEL_FEATURE_ROWS))

        # read_bed_file converts BED coordinates to 1-based, so the fixture's 6000..7000 lands as
        # 6001..7000. add_gene_level_features writes a GENE track entry twice (once as 'gene', once as
        # 'mRNA'), and both rows carry the same parent_id, which is the counter value rather than the
        # feature's own id -- see quirk 3.
        constant = sorted((feature.feature, feature.start, feature.end, feature.parent_id)
                          for feature in gene_features if feature.name == 'IGHCH')
        self.assertEqual(constant, [('gene', 6001, 7000, 6), ('mRNA', 6001, 7000, 6)])

        # every gene-level feature is attached to the assembly it was built from, and none of them
        # carries an allele -- allele-level features are a separate set entirely (see row counts below)
        self.assertEqual(sorted({feature.refseq.name for feature in gene_features}), ['igh'])
        self.assertEqual(session.query(Feature).filter_by(feature_level='allele').count(), 7,
                         'one allele-level feature per Sequence the build created')

    def test_row_counts_match_the_derived_expectations(self):
        self.assertRowCounts(self.open_reader(self.result), ASM_EXPECTED_ROW_COUNTS)


class GenomicRepeatedAllele(GenomicBuildCase):
    def test_same_allele_on_both_haplotypes_shares_features(self):
        first = annotation_row('SUB01', 'IGHV3-20*01', 'IGHV3-20',
                               'V-REGION', V_SEQUENCE, '86M', SPACER_SEQUENCE)
        second = first.copy()
        first[ANNOT_COLS.index('haplotype')] = 'h=1'
        second[ANNOT_COLS.index('haplotype')] = 'h=2'
        result = self.build(rows_override=lambda mode: [first, second])

        self.assertTrue(result.ok, 'build did not complete: %s' % (result.error,))
        session = self.open_reader(result)
        sample = session.query(Sample).filter_by(sample_id='S1').one()
        allele = session.query(Sequence).filter_by(name='IGHV3-20*01').one()
        allele_link = session.query(SampleSequence).filter_by(sample=sample, sequence=allele).one()
        self.assertEqual((allele_link.haplotype, allele_link.haplo_count), ('1,h2', 2))
        self.assertEqual([(feature.name, feature.feature_type) for feature in allele.features],
                         [('IGHV3-20*01', 'V-REGION')])

        spacer = session.query(Sequence).filter_by(type='V-SPACER').one()
        spacer_link = session.query(SampleSequence).filter_by(sample=sample, sequence=spacer).one()
        self.assertEqual((spacer_link.haplotype, spacer_link.haplo_count), ('1,h2', 2))
        self.assertEqual([feature.feature_type for feature in spacer.features], ['V-SPACER'])


# ---------------------------------------------------------------- issue #90: sample skip --------

class GenomicSampleWithoutReferenceAssembly(GenomicBuildCase):
    """A sample whose metadata names no reference assembly is skipped cleanly (issue #90).

    create_sample() leaves ref_seq_id as None when the metadata row's reference_assembly is empty or
    contains 'none', and create_features() used to dereference sample.ref_seq.name unconditionally --
    so the whole build escaped create_dataset with a bare AttributeError. Per the maintainer's decision
    on the issue, such a sample is now skipped with a warning instead, and genes the location BEDs do
    not list are reported rather than raising mid-import."""

    def test_a_sample_naming_no_assembly_is_skipped_while_the_others_import(self):
        # S1's metadata row is the one that names no assembly; the build completes regardless
        result = self.build(mode=MODE_ASM,
                            metadata_mutate=lambda rows: rows[0].update(reference_assembly=''))
        self.assertTrue(result.ok, 'build escaped: %s' % (result.error,))
        self.assertIn('sample SYN_P1_I1_S1 has no reference assembly', result.output)

        session = self.open_reader(result)
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}
        skipped = samples['S1']
        self.assertIsNone(skipped.ref_seq)
        # process_row() still resolves and links the skipped sample's alleles
        self.assertEqual({association.sequence.name for association in skipped.sequence_associations},
                         {'IGHV3-20*01', 'IGHD3-3*01', 'IGHJ4*01', 'IGHCH'})
        # the samples that do name the assembly keep their allele-level features ...
        self.assertEqual({feature.name for feature in
                          session.query(Feature).filter_by(feature_level='allele')},
                         {'IGHV2-7*XNEW', 'IGHV3-20*DOTTED'})
        # ... and gene-level features come from the BEDs, not from any sample, so they are unaffected
        self.assertEqual(session.query(Feature).filter_by(feature_level='gene').count(), 7)

    def test_a_build_whose_samples_all_name_no_assembly_completes(self):
        # the reproduction from issue #90: every metadata row names 'none'
        result = self.build(mode=MODE_ASM,
                            metadata_mutate=lambda rows: [row.update(reference_assembly='none') for row in rows])
        self.assertTrue(result.ok, 'build escaped: %s' % (result.error,))
        self.assertEqual(result.output.count('has no reference assembly'), 6,
                         'one warning per annotation record across the three samples')

        session = self.open_reader(result)
        self.assertEqual(session.query(Feature).filter_by(feature_level='gene').count(), 7)
        self.assertEqual(session.query(Feature).filter_by(feature_level='allele').count(), 0)
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}
        self.assertEqual(sorted(samples), ['S1', 'S2', 'S3'])
        self.assertEqual(len(samples['S1'].sequence_associations), 4)
        self.assertEqual(len(samples['S2'].sequence_associations), 1)
        self.assertEqual(len(samples['S3'].sequence_associations), 1)

    def test_a_gene_absent_from_the_location_beds_is_reported_and_stored_without_coordinates(self):
        # IGHV5-51 is known to gene_order.py but missing from every location BED: the lookups below
        # used to index reference_features directly, so this raised KeyError mid-loop instead of
        # being reported
        extra_record = annotation_row('SUB01', 'IGHV5-51*XNEW', 'IGHV5-51', 'V-REGION', V_SEQUENCE, '86M')

        def extend_gene_order(root, tree):
            write_file(tree.gene_order_path, GENE_ORDER_PY.replace("'IGHV2-7']", "'IGHV2-7', 'IGHV5-51']"))

        result = self.build(mode=MODE_ASM,
                            rows_override=lambda mode: annotation_rows(mode) + [extra_record],
                            prepare=extend_gene_order)
        self.assertTrue(result.ok, 'build escaped: %s' % (result.error,))
        self.assertIn('no REGION or EXON_2 coordinates for gene IGHV5-51', result.output)

        session = self.open_reader(result)
        feature = session.query(Feature).filter_by(name='IGHV5-51*XNEW', feature_level='allele').one()
        self.assertEqual((feature.start, feature.end), (0, 0))


# --------------------------------------------------------------------------- dummy reference ----

class GenomicDummyReference(GenomicBuildCase):
    """A dataset that declares no Reference_assemblies at all."""

    MODE = MODE_DUMMY

    def test_dummy_reference_creates_a_coordinateless_refseq_and_no_gene_features(self):
        result = self.build(mode=MODE_DUMMY)
        session = self.open_reader(result)

        ref_seq = session.query(RefSeq).one()
        # create_dataset saves a placeholder RefSeq rather than failing: empty sequence, no real coordinates
        self.assertEqual((ref_seq.name, ref_seq.length, ref_seq.reference, ref_seq.chromosome),
                         ('dummy', len('dummy'), '', 'dummy'))

        self.assertRowCounts(session, DUMMY_EXPECTED_ROW_COUNTS)

        # Issue #90: every sample in this build names no reference assembly, so each is skipped cleanly
        # instead of dereferencing the missing assembly -- no gene-level features and no allele-level
        # features at all, but the alleles themselves are still resolved and linked to their samples
        self.assertEqual(session.query(Feature).count(), 0)
        self.assertIn('sample SYN_P1_I1_S1 has no reference assembly', result.output)

    def test_constant_region_record_without_an_assembly_is_skipped_cleanly(self):
        # The reproduction for issue #90 in dummy mode: a C-REGION record for a sample whose metadata
        # names no assembly used to escape create_dataset as a bare AttributeError, because
        # create_features' C branch dereferences sample.ref_seq.name outside any guard. Per the
        # maintainer's decision the sample is now skipped cleanly, warning once per annotation record.
        c_record = annotation_row('SUB01', 'IGHCH', 'IGHCH', 'C-REGION', C_SEQUENCE, '75M')
        result = self.build(mode=MODE_DUMMY, rows_override=lambda mode: annotation_rows(mode) + [c_record])

        self.assertTrue(result.ok, 'build escaped: %s' % (result.error,))
        self.assertIn('sample SYN_P1_I1_S1 has no reference assembly', result.output)
        self.assertEqual(result.output.count('skipping IGHCH'), 1)

        session = self.open_reader(result)
        # All three samples complete and link their alleles; the skipped samples leave no features behind
        self.assertEqual(session.query(Feature).count(), 0)
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}
        self.assertEqual(sorted(samples), ['S1', 'S2', 'S3'])
        self.assertEqual({association.sequence.name for association in samples['S1'].sequence_associations},
                         {'IGHV3-20*01', 'IGHD3-3*01', 'IGHJ4*01', 'IGHCH'})
        self.assertTrue(all(sequence.appearances > 0 for sequence in session.query(Sequence).all()),
                        'calculate_appearances runs after the study loop and every build completes now')

    def test_dummy_dataset_still_imports_the_reference_set_and_splits_annotation(self):
        result = self.build(mode=MODE_DUMMY)
        session = self.open_reader(result)
        sequences = {sequence.name: sequence for sequence in session.query(Sequence).all()}

        # The dummy branch never reaches the assembly stage, but reference intake and annotation splitting
        # are unaffected by it
        self.assertIn('IGHV3-20*01', sequences)
        samples = {sample.sample_id: sample for sample in session.query(Sample).all()}
        self.assertEqual(sorted(samples), ['S1', 'S2', 'S3'])
        # annotation_rows(MODE_DUMMY) holds no C-region record, so S1's split file has three alleles and
        # the path it points at is on disk inside this dataset's own samples/ tree
        self.assertTrue(annotation_file_exists(result.tree.root, samples['S1']))
        self.assertEqual(sample_annotation_alleles(result.tree.root, samples['S1']),
                         ['IGHD3-3*01', 'IGHJ4*01', 'IGHV3-20*01'])


# --------------------------------------------------------------------------- failure cases ------

class GenomicBuildFailures(GenomicBuildCase):
    """Missing or invalid inputs, and the state each one leaves behind."""

    def test_missing_dataset_yml_is_reported_and_writes_no_database(self):
        result = self.build(prepare=lambda root, tree: os.remove(tree.dataset_yml))
        self.assertImportFailure(result, 'no yml file found in directory')
        self.assertFalse(os.path.exists(result.tree.database_path),
                         'read_yml_file runs before create_database, so no schema should exist')

    def test_multiple_yml_files_are_rejected_before_any_database_exists(self):
        result = self.build(prepare=lambda root, tree: write_file(os.path.join(root, 'study-notes.yml'), 'notes: true\n'))
        self.assertImportFailure(result, 'multiple yml files found in directory')
        self.assertFalse(os.path.exists(result.tree.database_path))

    def test_missing_reference_set_version_keeps_an_empty_database(self):
        # The presence check runs before read_gene_order and before any commit, so only the schema exists
        result = self.build(dataset_mutate=lambda dataset: dataset.pop('Reference_set_version'))
        self.assertImportFailure(result, 'Error - Reference_set_version is missing from the study metadata.')
        session = self.open_reader(result)
        self.assertTrue(os.path.exists(result.tree.database_path), 'the schema should already exist')
        self.assertEqual(self.data_row_counts(session), {}, 'no row of any kind should have been committed')

    def test_missing_reference_sets_keeps_an_empty_database(self):
        result = self.build(dataset_mutate=lambda dataset: dataset.pop('Reference_sets'))
        self.assertImportFailure(result, 'Error - Reference_sets is missing from the study metadata.')
        session = self.open_reader(result)
        self.assertEqual(self.data_row_counts(session), {}, 'no row of any kind should have been committed')

    def test_missing_study_metadata_column_is_reported_and_leaves_no_miaire_rows(self):
        # Popping a value would not remove its column -- DictWriter puts it back with an empty value -- so the
        # header itself has to lose it before check_required_fields() can name it.
        result = self.build(prepare=lambda root, tree: drop_metadata_columns(root, ['study_type']))

        self.assertImportFailure(result, 'Error - metadata attributes missing: study_type')
        session = self.open_reader(result)
        self.assertRowCounts(session, REFERENCE_ONLY_ROW_COUNTS)

    def test_invalid_study_type_value_is_reported_and_leaves_no_miaire_rows(self):
        # The column is present but not JSON, so create_study's json.loads() fails first and no missing-field
        # error is reported for it.
        result = self.build(metadata_mutate=lambda rows: rows[0].__setitem__('study_type', 'bogus'))

        self.assertImportFailure(
            result, 'Error - study type is not a valid ontology object: Expecting value: line 1 column 1 (char 0)')
        session = self.open_reader(result)
        self.assertRowCounts(session, REFERENCE_ONLY_ROW_COUNTS)

    def test_missing_sample_metadata_column_is_reported_after_the_lookup_rows_land(self):
        result = self.build(prepare=lambda root, tree: drop_metadata_columns(root, ['anatomic_site']))

        # quirk 2: create_subject and each lookup helper commit their own unit of work, so the reference intake,
        # row one's Study and Patient plus its three lookups survive; create_sample rejected the row on its very
        # first field check, so no Sample exists at all.
        self.assertImportFailure(result, 'Error - metadata attributes missing: anatomic_site')
        session = self.open_reader(result)
        self.assertRowCounts(session, LOOKUP_ROWS_WITHOUT_A_SAMPLE)

    def test_unknown_reference_assembly_is_rejected_without_any_sample(self):
        result = self.build(metadata_mutate=lambda rows: [row.update(reference_assembly='nope') for row in rows])

        # create_sample cannot resolve the assembly it was told to use, so only the first row's lookup chain ran;
        # every later metadata row is abandoned at the same check.
        self.assertImportFailure(result, 'Error - reference assembly nope not found in database.')
        session = self.open_reader(result)
        self.assertRowCounts(session, LOOKUP_ROWS_WITHOUT_A_SAMPLE)

    def test_invalid_sex_on_the_last_row_leaves_earlier_samples_committed(self):
        result = self.build(metadata_mutate=lambda rows: rows[2].__setitem__('sex', 'X'))

        # create_subject maps sex through a fixed list, and the ImportException it raises for anything else is
        # caught at create_dataset's top level and printed (quirk 1). The message names the study and subject_id
        # and calls the entity a subject, matching what it validates.
        self.assertImportFailure(result, 'study SYN_P1 subject SUB03: invalid sex: X')
        session = self.open_reader(result)
        # quirk 2: rows one and two each committed their own unit of work before row three was rejected, so the
        # first two subjects and samples are stored while row three's pending lookups were discarded -- and row
        # three's DOTTED allele never got written either.
        self.assertRowCounts(session, {
            'data_pro': 1, 'details': 1, 'feature': 13, 'gene': 5, 'patient': 2,
            'ref_seq': 1, 'sample': 2, 'sample_sequence': 6, 'seq_protocol': 1,
            'sequence': 6, 'sequence_feature': 6, 'study': 1, 'tissue_pro': 1,
        })

        sequences = {sequence.name for sequence in session.query(Sequence).all()}
        self.assertNotIn('IGHV3-20*DOTTED', sequences, "the rejected row's allele should not have been stored")

    def test_absent_gene_order_file_is_skipped_and_reference_genes_still_import(self):
        # Without gene_order.py the reference FASTA is still read, so its alleles land -- but IGHV2-7, which
        # only gene_order.py declared, is gone by the time sample S2 needs it for its novel allele. save_novel_allele
        # reports that once and returns None, and process_row() skips the record instead of passing the None on to
        # update_sample_sequence_link(), so the build finishes and S3 still imports after all.
        result = self.build(prepare=lambda root, tree: os.remove(tree.gene_order_path))

        self.assertTrue(result.ok, 'an unresolvable gene should be a reported skip, not an escaped AttributeError')
        self.assertIn('gene_order.py not found - skipped', result.output)
        self.assertEqual(result.output.count("Can't add sequence IGHV2-7*XNEW: gene IGHV2-7 not found"), 1,
                         'the missing gene should be reported exactly once')

        session = self.open_reader(result)
        # S1's five records plus its hashed spacer allele and the reference set commit as usual; S2 contributes
        # nothing because its one record was skipped, so this is the baseline ASM build minus that sequence and
        # its link, feature and gene-level work, with allele aliases still collected at the end.
        self.assertRowCounts(session, {
            'allele_aliases': 1, 'data_pro': 1, 'details': 1, 'feature': 13, 'gene': 4, 'patient': 3,
            'ref_seq': 1, 'sample': 3, 'sample_sequence': 6, 'seq_protocol': 1,
            'sequence': 6, 'sequence_feature': 6, 'study': 1, 'tissue_pro': 1,
        })

        sequences = {sequence.name for sequence in session.query(Sequence).all()}
        self.assertNotIn('IGHV2-7*XNEW', sequences, "the record whose gene was missing must not have been stored")
        self.assertIn('IGHV3-20*DOTTED', sequences, 'records after the skipped one should still import')

        genes = {gene.name: gene for gene in session.query(Gene).all()}
        # save_gene only gets default ordering and no pseudo-gene flags without the order file
        self.assertEqual(sorted(genes), ['IGHCH', 'IGHD3-3', 'IGHJ4', 'IGHV3-20'])
        for gene in genes.values():
            self.assertEqual((gene.locus_order, gene.alpha_order), (0, 0))
        self.assertFalse(genes['IGHD3-3'].pseudo_gene, 'PSEUDO_GENES should not have been read')

    def test_incomplete_gene_order_file_is_reported_with_the_missing_name(self):
        # Issue #92: a gene_order.py that is present but incomplete used to escape read_gene_order as a
        # bare AttributeError -- no gene, file or field named -- which create_dataset does not catch, so
        # the build died before any reference set was imported. Each of the three module-level names is
        # now validated up front and reported as an ImportException, which create_dataset catches and
        # prints (quirk 1's caught path).
        for missing in ('ALPHA_ORDER', 'LOCUS_ORDER', 'PSEUDO_GENES'):
            with self.subTest(missing=missing):
                result = self.build(prepare=lambda root, tree, missing=missing: write_file(
                    tree.gene_order_path, gene_order_without(missing)))

                self.assertImportFailure(result, f'gene_order.py is missing {missing}')

                # read_gene_order runs before any reference set is imported and commits nothing before
                # the validation, so the build stops with the schema and no row of any kind.
                session = self.open_reader(result)
                try:
                    self.assertEqual(self.data_row_counts(session), {},
                                     'the build should stop before any row is committed')
                finally:
                    session.close()
                    session.bind.dispose()

    def test_novel_allele_for_a_gene_absent_everywhere_is_reported_and_skipped(self):
        # save_novel_allele returns None when the gene is absent from both gene_order.py and the reference set, so
        # this record cannot be stored at all; process_row() skips it rather than handing that None to
        # update_sample_sequence_link(). The record needs a fourth metadata row so no other sample's state changes
        # underneath this check.
        extra_record = annotation_row('SUB04', 'IGHD5-2*XNOVEL', 'IGHD5-2', 'D-REGION', D_SEQUENCE, '30M')

        def add_subject(rows):
            # A copy of the first row, so only the subject and sample identifiers change; metadata_rows() is
            # mode-dependent, so calling it here would set reference_assembly to the mode's own name instead
            rows.append(dict(rows[0], subject_id='SUB04', sample_id='S4'))

        result = self.build(metadata_mutate=add_subject, rows_override=lambda mode: annotation_rows(mode) + [extra_record])

        self.assertTrue(result.ok, 'a gene absent from every source should be a reported skip, not an escape')
        self.assertIn("Can't add sequence IGHD5-2*XNOVEL: gene IGHD5-2 not found", result.output)

        session = self.open_reader(result)
        counts = self.data_row_counts(session)
        # Every sample now commits, including the fourth; S4's one record contributed no allele or link, so the row
        # set is the baseline ASM build plus S4's patient and sample.
        self.assertEqual(counts, dict(ASM_EXPECTED_ROW_COUNTS, patient=4, sample=4))

        sequences = {sequence.name for sequence in session.query(Sequence).all()}
        self.assertNotIn('IGHD5-2*XNOVEL', sequences, 'no partial allele row should have been committed')
        self.assertIn('IGHV2-7*XNEW', sequences)
        self.assertIn('IGHV3-20*DOTTED', sequences)

    def test_conflicting_assembly_declarations_are_not_reconciled(self):
        # quirk 4: reference_features is reassigned per declared assembly, so the gene-level feature pass sees
        # only the last declaration's coordinate dict -- and a second declaration whose tracks are keyed under its
        # own name makes that key simply absent, which add_gene_level_features then raises on.
        result = self.build(extra_assembly=True)

        message = self.assertEscaped(result, 'KeyError')
        self.assertEqual(message, "'IGHB'",
                         'the escape should be the missing coordinate dict for the second declared assembly')
        self.assertIn('Processed reference set reference/IGH_genes.fasta for species Human dataset IGH',
                      result.output, 'reference intake completed before the assemblies were reconciled')

        session = self.open_reader(result)
        # The escape happened after create_dataset's pre-study commit, so only what that commit already landed
        # is there: reference state and no gene-level features, samples or MiAIRR rows at all.
        self.assertEqual(self.data_row_counts(session), {'details': 1, 'gene': 5, 'sequence': 4})

    def test_annotation_record_cache_is_scoped_to_build_and_reloads_changed_source(self):
        first_root = self._tmp_root
        second_root = os.path.join(first_root, 'dataset-b')

        dataset_a_rows = records_for_subject(annotation_rows(MODE_ASM), 'SUB01') + [
            annotation_row('SUB01', 'IGHV3-20*AONLY', 'IGHV3-20', 'V-REGION', V_SEQUENCE, '86M')]

        def dataset_b_annotation(mode):
            return records_for_subject(annotation_rows(mode), 'SUB02') + \
                   records_for_subject(annotation_rows(mode), 'SUB03')

        # Each build reads its own annotation.csv once and reuses that parsed source across its samples.
        with patch.object(db.igenotyper, 'read_csv', wraps=db.igenotyper.read_csv) as read_annotation:
            first = self.build(root=first_root, rows_override=lambda mode: dataset_a_rows)
            second = self.build(root=second_root, rows_override=dataset_b_annotation)
        self.assertTrue(first.ok, first.error)
        self.assertTrue(second.ok, second.error)
        self.assertEqual(read_annotation.call_args_list, [call('annotation.csv'), call('annotation.csv')])

        first_reader = self.open_reader(first)
        first_samples = {sample.sample_id: sample for sample in first_reader.query(Sample).all()}
        self.assertTrue(annotation_file_exists(first_root, first_samples['S1']))
        first_sample_annotation = sample_annotation_path(first_root, first_samples['S1'])
        self.assertEqual(
            read_annotation_records(first_sample_annotation),
            read_annotation_records(os.path.join(first_root, 'annotation.csv')),
            'when every source row matches S1, its exported annotation must contain all source records',
        )

        reader = self.open_reader(second)
        samples = {sample.sample_id: sample for sample in reader.query(Sample).all()}

        self.assertTrue(samples['S1'].annotation_path.endswith('missing.html'))
        self.assertEqual(list(samples['S1'].sequences), [])
        self.assertEqual(sorted(sample_annotation_alleles(second_root, samples['S2'])), ['IGHV2-7*XNEW'])
        self.assertEqual(sorted(sample_annotation_alleles(second_root, samples['S3'])), ['IGHV3-20*DOTTED'])
        self.assertEqual({sequence.name for sequence in samples['S2'].sequences}, {'IGHV2-7*XNEW'})
        self.assertEqual({sequence.name for sequence in samples['S3'].sequences}, {'IGHV3-20*DOTTED'})

        source_alleles = read_split_annotation(os.path.join(second_root, 'annotation.csv'))
        self.assertNotIn('IGHV3-20*AONLY', source_alleles, "dataset B's own annotation file has no such allele")

        # Release the open SQLite reader before create_dataset removes and recreates this database path.
        reader_engine = reader.bind
        reader.close()
        reader_engine.dispose()

        def changed_dataset_b_annotation(mode):
            rows = dataset_b_annotation(mode)
            for row in rows:
                if row[ANNOT_COLS.index('subject')] == 'SUB02':
                    row[ANNOT_COLS.index('vdjbase_allele')] = 'IGHV2-7*XREBUILT'
            return rows

        with patch.object(db.igenotyper, 'read_csv', wraps=db.igenotyper.read_csv) as read_annotation:
            rebuilt = self.build(root=second_root, rows_override=changed_dataset_b_annotation)
        self.assertTrue(rebuilt.ok, rebuilt.error)
        self.assertEqual(read_annotation.call_args_list, [call('annotation.csv')])

        rebuilt_reader = self.open_reader(rebuilt)
        rebuilt_samples = {sample.sample_id: sample for sample in rebuilt_reader.query(Sample).all()}
        self.assertEqual(sorted(rebuilt_samples), ['S1', 'S2', 'S3'])
        self.assertTrue(annotation_file_exists(second_root, rebuilt_samples['S1']),
                        'the annotation file describes no records for S1, so missing.html should exist')
        self.assertTrue(rebuilt_samples['S1'].annotation_path.endswith('missing.html'))
        self.assertEqual(sorted(sample_annotation_alleles(second_root, rebuilt_samples['S2'])), ['IGHV2-7*XREBUILT'])
        self.assertEqual(sorted(sample_annotation_alleles(second_root, rebuilt_samples['S3'])), ['IGHV3-20*DOTTED'])
        rebuilt_s2 = {sequence.name for sequence in rebuilt_samples['S2'].sequences}
        self.assertIn('IGHV2-7*XREBUILT', rebuilt_s2)
        self.assertNotIn('IGHV2-7*XNEW', rebuilt_s2)
        counts = self.data_row_counts(rebuilt_reader)
        self.assertEqual(counts['sequence'], 6)
        self.assertEqual(counts['sample_sequence'], 2, 'only S2 and S3 describe any allele')
