#!/usr/bin/env python3
"""
Generate reproducible builder fixtures for the G1 (repertoire / make_vdjbase_db.py) and
G2 (genomic database / make_genomic_db.py) release-comparison builders in digby_backend.

The fixture trees are deliberately minimal but exercise the code paths that matter for the
3.9 -> 3.14 comparison:

  G1 (vdjbase_fixture/)
    - reference/gene_order.py           custom LOCUS_ORDER / ALPHA_ORDER / PSEUDO_GENES
    - reference/alleles.fasta           ONE file, bare '>NAME' headers; duplicate sequences
                                        exercise the 'similar'-merge path (IGHJ4*02_03,
                                        IGHD3-9*02); *Del alleles are auto-added per gene
    - reference/aliases/fake_aliases.fasta  exercises add_alias_sets on a sequence-matched allele
    - samples/P1/P1_F001_S1/*          genotype TSV (tigger format) exercising:
                                        ambiguous underscore token resolving via similar-ilike,
                                        plain tokens, 'Del' token zero-support path,
                                        k_diff scoring; haplotype .tsv mirroring the real
                                        16-column layout (one resolvable '_'-token -> HaplotypeEvidence,
                                        one unresolvable token -> warning); ogrdb report + plots.
    - projects.yml                      per-sample metadata (YML-exclusive path).

  G2 (genomic_fixture/)
    - dataset.yml                       Reference_set_version / Reference_sets / Studies entry
                                        with IGenotyper annotation_method and bam_dir (empty
                                        -> exercises the missing-bam ERROR + missing.html path)
    - reference/genomic_fixture.fasta   gapped V record (leading dots, number_v functionality),
                                        J record matching annotation; alias_sets subdir exercises
                                        add_alias_sets (IMGT pipe header convention).
    - metadata.csv                      union of ALL required_fields columns (93 unique);
                                        ontology JSON values use real ids captured from the
                                        approved reference DB where known.
    - annotation.csv                    one matched-allele row (IGHJ4*02) + one novel row under
                                        an existing gene (IGHJ4*99), consistent J-REGION/CIGARs,
                                        haplotype 'h=1'/'h=2'.

Synthetic sequences are fixed literals below (documented as synthetic; they are NOT donor data).
Expected records for these fixtures are captured from the actual reference-only builder runs
(see release-comparison-proposal.md), not guessed here.

Usage: python3 make_fixtures.py <out_root>
"""
import csv
import os
import sys

# --------------------------------------------------------------------------- sequences
# Fixed synthetic DNA (no natural origin claimed). Keep all uppercase [ACGT].
SEQ_D1 = 'CAGCTGCGTTCGGATCACTTAGTGCCATAACAAATGATTTTAATGAATCATGCTTCTTTTAA'          # 60 nt, IGHD1-1*01
SEQ_J4 = 'GTGTCTACTTCGGTTCCAATTGCAGTAGCTAAATTTAATGCAGGATGCTTTTTCAAAAACCCCACCCCGGGGGAATCAGTGT'  # 70 nt, IGHJ4*02 (shared with IGHJ4*02_03)
SEQ_D3 = 'TGCTGCCTGGCCTGGTGTTTCGGACTATTATAAAATGGCATCTTTTTTCCCGGGGGCCAAGGTAC'        # 56 nt, IGHD3-9*01 (shared with IGHD3-9*02)

# G2 sequences
SEQ_J4_G2 = 'GATTTCTACTTCGGTTCCAATTGCAGTAGCTAAATTTAATGCAGGATGCTTTTTCAAAAACCCCACCCCGGGGGAATCAGTGT'  # 70 nt IGHJ4*02 in G2
SEQ_J4_G2_NOVEL = SEQ_J4_G2[:9] + 'C' + SEQ_J4_G2[10:]   # single-base variant (position 10 A->C)
assert len(SEQ_J4_G2_NOVEL) == len(SEQ_J4_G2) and SEQ_J4_G2_NOVEL != SEQ_J4_G2
SEQ_V_GAPPED = '.' * 9 + 'ACTTTGTCAGCTGTGGGGGTTTTTCTACTATGGTAGCATTTCAAAAACCCCCTCCCCGGGGAA'  # 60 nt ungapped, leading dots (gapped V)

NOVEL_J_CIGAR = '%dM' % len(SEQ_J4_G2_NOVEL)
REF_J_CIGAR = '%dM' % len(SEQ_J4_G2)


def write(path, content):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w', newline='') as fo:
        fo.write(content)


# --------------------------------------------------------------------------- G1 fixture
G1_GENE_ORDER = """LOCUS_ORDER = ['IGHJ4', 'IGHD2-2']
ALPHA_ORDER = ['IGHD1-1']
PSEUDO_GENES = ['IGHD3-9']
"""

G1_FASTA = '\n'.join([
    '>IGHD1-1*01', SEQ_D1, '',
    '>IGHJ4*02', SEQ_J4, '',
    # duplicate sequence: merges into IGHJ4*02.similar as '|IGHJ4*02_03|' (no own row)
    '>IGHJ4*02_03', SEQ_J4, '',
    '>IGHD3-9*01', SEQ_D3, '',
    # duplicate sequence: merges into IGHD3-9*01.similar as '|IGHD3-9*02|' (no own row)
    '>IGHD3-9*02', SEQ_D3, '',
])

# alias set: header convention is IMGT pipe form; the text after '|' becomes the alias value.
G1_ALIAS_FASTA = '>alias_fixture|IGHJ4*02_03\n%s\n' % SEQ_J4.lower()

GENOTYPE_HEADER = '\t'.join([
    'gene', 'alleles', 'counts', 'total', 'note', 'kh', 'kd', 'kt', 'kq', 'k_diff',
    'GENOTYPED_ALLELES', 'Freq_by_Seq', 'Freq_by_Clone',
])
GENOTYPE_ROWS = [
    # ambiguous underscore token -> parse_ambiguous_allele -> resolves via similar-ilike;
    # count=0 because raw token '02_03' is not a key in allele_counts (documented behaviour)
    ['IGHJ4', '02,03', '18,1', '19', 'fixture', '0', '0', '0', '0', '0.25', '02_03', '158;60', '158;60'],
    ['IGHD1-1', '01', '5', '5', 'fixture', '0', '0', '0', '0', '1', '01', '1;0', '1;0'],
    # 'Del' token exercises the zero-support path (freq/count/score all zero) alongside a real '01'
    ['IGHD3-9', 'del,01', '4,7', '11', 'fixture', '0', '0', '0', '0', '1', 'Del,01', '0;7', '0;3'],
]

HAPLO_HEADER = '\t'.join([
    'subject', 'gene', 'TRBD2_01', 'TRBD2_02', 'alleles', 'proirs_row', 'proirs_col',
    'counts1', 'k1', 'counts2', 'k2', 'counts3', 'k3', 'counts4', 'k4', 'TOTAL',
])
HAPLO_ROWS = [
    # symmetric difference {'02','02_03'}: '_'-token resolves via pipeline-name map -> HaplotypeEvidence
    ['CI10', 'IGHJ4', '02', '02_03', '01,02_03', '0.5,0.5', 'fixtureA',
     '10', '0.5', '8', '0.4', '5', '0.25', '3', '0.15', '0', '23'],
    # '_'-token NOT in Alleles table -> warning "present in haplotype file ... not in the Alleles table"
    ['CI11', 'IGHJ4', '02', '02_319AGAGA', '01,02_319AGAGA', '0.5,0.5', 'fixtureB',
     '7', '0.6', '6', '0.5', '4', '0.3', '2', '0.2', '0', '19'],
]

# ogrdb_report.csv: minimal header subset (novel-free fixture -> file only records a path)
OGRDB_REPORT = 'sequence_id,closest_reference,nt_sequence_gapped\nfixtureseq,,%s\n' % SEQ_J4

PROJECTS_YML = """FixtureProject:
  Accession id: 'PRJ_FIXTURE_1'
  Contact: 'Fixture Contact'
  Institute: 'Fixture Institute'
  Researcher: 'Fixture Researcher'
  Reference: 'PMID00000000'
  Number of Subjects: 1
  Number of Samples: 1
  Subjects:
    P1_F001:
      Original name: 'P1_F001'
      Sex: 'F'
      Age: '70'
      Country: 'UK'
      Ethnic: ''
      Cohort: 'Fixture cohort'
      Health Status: 'Healthy'
  Genotype Detections:
    FixtureGD:
      Name: 'FixtureGD'
      Pre-processing: 'fixture-preproc 1.0'
      Alignment Tool: 'fixture-aligner 2.0'
      Aligner Version: '2.0'
      Alignment reference v: 'fixture-v3'
      Alignment reference d: 'fixture-d3'
      Alignment reference j: 'fixture-j4'
      Genotyper Tool: 'tigger'
      Genotyper Version: '1.0'
      Haplotyper Tool: 'haplowalkr'
      Haplotyper Version: '1.0'
      single_assignment: false
      Repertoire or Germline: 'germline'
  Sequence Protocol:
    FixtureSP:
      Name: 'FixtureSP'
      Helix: 'DNA'
      UMI: 'IG-Capture'
      Primer 3 location: 'FR3'
      Primer 5 location: 'FR5'
      Sequencing_length: 'partial'
      Sequencing_platform: 'SEQUELII'
  Tissue Processing:
    FixtureTP:
      Name: 'FixtureTP'
      Tissue: 'blood'
      Cell Type: 'PBMC'
      Isotype: ''
      Species: ''
      Sub Cell Type: ''
  Samples:
    P1_F001_S1:
      Name: 'P1_F001_S1'
      Reads: 100
      Sample Group: 'A'
      Chain: 'IGH'
      Subject Name: 'P1_F001'
      Genotype Detection Name: 'FixtureGD'
      Sequence Protocol Name: 'FixtureSP'
      Tissue Processing Name: 'FixtureTP'
"""


def build_g1(root):
    write(os.path.join(root, 'reference/gene_order.py'), G1_GENE_ORDER)
    write(os.path.join(root, 'reference/alleles.fasta'), G1_FASTA)
    write(os.path.join(root, 'reference/aliases/fake_aliases.fasta'), G1_ALIAS_FASTA)
    sample_dir = os.path.join(root, 'samples/P1/P1_F001_S1')
    os.makedirs(sample_dir, exist_ok=True)
    with open(os.path.join(sample_dir, 'P1_F001_S1_genotype.tsv'), 'w', newline='') as fo:
        w = csv.writer(fo, lineterminator='\n', delimiter='\t')
        w.writerow(GENOTYPE_HEADER.split('\t'))
        for row in GENOTYPE_ROWS:
            w.writerow(row)
    with open(os.path.join(sample_dir, 'P1_F001_S1_gene-IGHJ4-02_03_haplotype.tsv'), 'w', newline='') as fo:
        w = csv.writer(fo, lineterminator='\n', delimiter='\t')
        w.writerow(HAPLO_HEADER.split('\t'))
        for row in HAPLO_ROWS:
            w.writerow(row)
    write(os.path.join(sample_dir, 'P1_F001_S1_ogrdb_report.csv'), OGRDB_REPORT)
    write(os.path.join(sample_dir, 'P1_F001_S1_ogrdb_plots.pdf'), '%PDF-fixture-placeholder\n')
    write(os.path.join(root, 'projects.yml'), PROJECTS_YML)


# --------------------------------------------------------------------------- G2 fixture
G2_GENE_ORDER = """LOCUS_ORDER = ['IGHJ4', 'IGHV3-2']
ALPHA_ORDER = ['IGHV3-2', 'IGHJ4']
PSEUDO_GENES = []
"""

G2_FASTA = '\n'.join([
    '>IGHV3-2*01', SEQ_V_GAPPED, '',
    '>IGHJ4*02', SEQ_J4_G2, '',
])

G2_ALIAS_FASTA = '>fixture_alias|IGHJ4*02\n%s\n' % SEQ_J4_G2

DATASET_YML = """Reference_set_version: fixture-1
Reference_sets:
  - reference/genomic_fixture.fasta
Studies:
  FixtureStudy:
    annotation_method: IGenotyper
    annotation_reference: https://www.frontiersin.org/article/10.3389/fimmu.2020.02136
    metadata_file: metadata.csv
    annotation_file: annotation.csv
    bam_dir: bam
"""

# required_fields() unions from db.genomic_maint (verified against c258641)
REQUIRED = {
    'study': ['study_id', 'accession_reference', 'study_title', 'study_description', 'study_type',
              'inclusion_exclusion_criteria', 'grants', 'study_contact', 'collected_by', 'lab_name',
              'lab_address', 'submitted_by', 'pub_ids', 'keywords_study'],
    'patient': ['subject_id', 'synthetic', 'species', 'sex', 'age_min', 'age_max', 'age_unit',
                'age_event', 'ancestry_population', 'ethnicity', 'race', 'strain_name',
                'linked_subjects', 'link_type', 'study_group_description', 'disease_diagnosis',
                'disease_length', 'disease_stage', 'prior_therapies', 'immunogen', 'intervention',
                'medical_history'],
    'sample': ['sample_id', 'sample_type', 'anatomic_site', 'disease_state_sample',
               'collection_time_point_relative', 'collection_time_point_relative_unit',
               'collection_time_point_reference', 'biomaterial_provider', 'reference_assembly'],
    'tissuepro': ['tissue_processing', 'tissue', 'cell_subset', 'cell_phenotype', 'cell_species',
                  'single_cell', 'cell_number', 'cells_per_reaction', 'cell_storage', 'cell_quality',
                  'cell_isolation', 'cell_processing_protocol'],
    'seqprotocol': ['template_class', 'template_quality', 'template_amount', 'template_amount_unit',
                    'library_generation_method', 'library_generation_protocol',
                    'library_generation_kit_version', 'complete_sequences', 'physical_linkage',
                    'pcr_target_locus', 'forward_pcr_primer_target_location',
                    'reverse_pcr_primer_target_location', 'sequencing_run_id',
                    'total_reads_passing_qc_filter', 'sequencing_platform', 'sequencing_facility',
                    'sequencing_run_date', 'sequencing_kit', 'read_length', 'paired_read_length'],
    'datapro': ['sequencing_data_id', 'primary_annotation', 'file_type', 'filename', 'read_direction',
                'paired_filename', 'paired_read_direction', 'software_versions', 'paired_reads_assembly',
                'quality_thresholds', 'primer_match_cutoffs', 'collapsing_method',
                'data_processing_protocols', 'germline_database', 'data_processing_files',
                'analysis_provenance_id'],
}

ALL_REQUIRED = list(dict.fromkeys(sum(REQUIRED.values(), [])))
assert len(ALL_REQUIRED) == 93, len(ALL_REQUIRED)

# Row values. Ontology JSONs use ids observed in the approved reference DB where known;
# 'fixture:' prefixed ids are synthetic and documented as such.
ROW = {
    'study_id': 'PRJ_FIXTURE_1',
    'accession_reference': 'PRJ_FIXTURE_1',
    'study_title': 'Fixture study for release comparison',
    'study_description': 'Synthetic fixture study; not donor data.',
    'study_type': '{"id": "NCIT: C16084", "label": "Observational Study"}',
    'inclusion_exclusion_criteria': '', 'grants': '', 'study_contact': 'Fixture Contact',
    'collected_by': 'Fixture Collector', 'lab_name': 'Fixture Lab',
    'lab_address': 'Fixture Institute', 'submitted_by': 'Fixture Researcher',
    'pub_ids': 'PMID00000000', 'keywords_study': '',
    'subject_id': 'SUBJ_FIXTURE_1',
    # '' rather than 'false': 'false'.upper() contains 'F' -> synthetic quirk would store True.
    'synthetic': '',
    'species': '{"id": "NCBITAXON: 9606", "label": "Homo sapiens"}',
    'sex': 'F',
    'age_min': '65', 'age_max': '72', 'age_unit': '{"id": "UO:0000036", "label": "year"}',
    'age_event': '', 'ancestry_population': 'UK', 'ethnicity': '', 'race': '', 'strain_name': '',
    'linked_subjects': '', 'link_type': '', 'study_group_description': 'Fixture cohort',
    'disease_diagnosis': '{"id": "fixture:diagnosis", "label": "Healthy"}',
    'disease_length': '', 'disease_stage': '', 'prior_therapies': '', 'immunogen': '',
    'intervention': '', 'medical_history': '',
    'sample_id': 'SMP_FIXTURE_1',
    'sample_type': 'peripheral blood sample', 'anatomic_site': 'blood',
    'disease_state_sample': 'Healthy', 'collection_time_point_relative': '',
    'collection_time_point_relative_unit': '', 'collection_time_point_reference': '',
    'biomaterial_provider': 'Fixture Provider', 'reference_assembly': 'none',
    'tissue_processing': 'fixture-tp 1.0',
    'tissue': '{"id": "fixture:blood", "label": "blood"}',
    'cell_subset': '{"id": "fixture:pbmc", "label": "PBMC"}',
    'cell_phenotype': '', 'cell_species': '{"id": "NCBITAXON: 9606", "label": "Homo sapiens"}',
    'single_cell': '', 'cell_number': '', 'cells_per_reaction': '', 'cell_storage': '',
    'cell_quality': '', 'cell_isolation': '', 'cell_processing_protocol': '',
    'template_class': 'DNA', 'template_quality': '', 'template_amount': '1000',
    'template_amount_unit': '',
    'library_generation_method': 'IG-Capture', 'library_generation_protocol': '',
    'library_generation_kit_version': '', 'complete_sequences': 'partial', 'physical_linkage': '',
    'pcr_target_locus': 'IGH', 'forward_pcr_primer_target_location': 'FR3',
    'reverse_pcr_primer_target_location': 'FR5', 'sequencing_run_id': '', 'total_reads_passing_qc_filter': '',
    'sequencing_platform': 'SEQUELII', 'sequencing_facility': 'Fixture Facility',
    'sequencing_run_date': '', 'sequencing_kit': '', 'read_length': '', 'paired_read_length': '',
    'sequencing_data_id': 'FIXTURE_1', 'primary_annotation': 'fixture-annotation 1.0',
    'file_type': '', 'filename': '', 'read_direction': '', 'paired_filename': '',
    'paired_read_direction': '', 'software_versions': '', 'paired_reads_assembly': '',
    'quality_thresholds': '', 'primer_match_cutoffs': '', 'collapsing_method': '',
    'data_processing_protocols': '', 'germline_database': '', 'data_processing_files': '',
    'analysis_provenance_id': '',
}


def build_g2(root):
    write(os.path.join(root, 'dataset.yml'), DATASET_YML)
    write(os.path.join(root, 'gene_order.py'), G2_GENE_ORDER)
    write(os.path.join(root, 'reference/genomic_fixture.fasta'), G2_FASTA)
    write(os.path.join(root, 'alias_sets/aliases/fake_aliases.fasta'), G2_ALIAS_FASTA)
    os.makedirs(os.path.join(root, 'bam'), exist_ok=True)
    write(os.path.join(root, 'bam/.gitkeep'), '')
    with open(os.path.join(root, 'metadata.csv'), 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=ALL_REQUIRED, lineterminator='\n')
        w.writeheader()
        w.writerow({k: ROW[k] for k in ALL_REQUIRED})
    annotation_header = ['sample_name', 'subject', 'project', 'gene', 'vdjbase_allele', 'notes',
                         'haplotype', 'J-REGION', 'J-REGION_CIGAR', 'sense']
    with open(os.path.join(root, 'annotation.csv'), 'w', newline='') as fo:
        w = csv.writer(fo, lineterminator='\n')
        w.writerow(annotation_header)
        w.writerow(['SMP_FIXTURE_1', 'SUBJ_FIXTURE_1', 'PRJ_FIXTURE_1', 'IGHJ4', 'IGHJ4*02', '',
                     'h=1', SEQ_J4_G2, REF_J_CIGAR, '+'])
        w.writerow(['SMP_FIXTURE_1', 'SUBJ_FIXTURE_1', 'PRJ_FIXTURE_1', 'IGHJ4', 'IGHJ4*99', '',
                     'h=2', SEQ_J4_G2_NOVEL, NOVEL_J_CIGAR, '+'])


def main():
    if len(sys.argv) != 2:
        print('usage: make_fixtures.py <out_root>')
        sys.exit(1)
    root = sys.argv[1]
    build_g1(os.path.join(root, 'vdjbase_fixture'))
    build_g2(os.path.join(root, 'genomic_fixture'))
    print('fixtures written under %s' % root)


if __name__ == '__main__':
    main()