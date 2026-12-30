"""Digger annotation intake: record-level failures and the declared assembly sense."""

import contextlib
import csv
import io
import os
import shutil
import tempfile
import unittest
from types import SimpleNamespace

from receptor_utils import simple_bio_seq as simple
from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from db.digger_assembly import process_digger_record
from db.genomic_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro
from db.genomic_db import Base, Feature, Gene, RefSeq, SampleSequence, Sequence

REF_SEQ = 'CAGTGCAGTGGCCGTCTCCAAGCGCCAGCACCAACTCGAAGTTGCTTTCGTGCCGTGA'
# a single base change away from the reference allele above, so novel naming can propose a new name for it
NOVEL_SEQ = REF_SEQ[:40] + 'A' + REF_SEQ[41:]
ASSEMBLY_SEQUENCE = REF_SEQ * 2

# every column process_digger_record() reads from an annotation record, defaults included
ANNOTATION_COLUMNS = (
    'contig', 'sense', 'imgt_score', 'imgt_match', 'seq', 'cirelli_match', 'functional', 'start', 'end',
    'start_rev', 'end_rev', '3_rss_start', '3_rss_end', 'l_part1_start', 'l_part1_end', 'l_part2_start',
    'l_part2_end', '5_rss_start', '5_rss_end',
)


def annotation_record(sequence, **overrides):
    record = dict.fromkeys(ANNOTATION_COLUMNS, '')
    record.update(dict(contig='igh', sense='+', seq=sequence, cirelli_match='IGHV3-20', functional='functional',
                       start='1', end=str(len(sequence))))
    record.update(overrides)
    return record


class DiggerAssemblyImportTests(unittest.TestCase):
    def setUp(self):
        self.engine = create_engine('sqlite://')
        Base.metadata.create_all(self.engine)
        self.session = sessionmaker(bind=self.engine)()

        study, tissue_pro, seq_protocol, data_pro = Study(), TissuePro(), SeqProtocol(), DataPro()
        self.session.add_all([study, tissue_pro, seq_protocol, data_pro])
        self.session.flush()
        patient = Patient(study=study)
        self.session.add(patient)
        self.session.flush()
        self.subject = Sample(
            sample_name='sample', study=study, patient=patient, seq_protocol=seq_protocol,
            tissue_pro=tissue_pro, data_pro=data_pro)
        self.session.add(self.subject)
        # process_digger_record() logs the subject by identifier, which no mapped column supplies
        self.subject.identifier = 'SUB01'
        self.session.flush()

        self.reference_allele = Sequence(name='IGHV3-20*1', sequence=REF_SEQ, type='V-REGION', novel=False,
                                         deleted=False, appearances=0)
        self.session.add(self.reference_allele)
        self.session.flush()

        workdir = tempfile.mkdtemp()
        self.dataset_dir = os.path.join(workdir, 'dataset')
        self.source_dir = os.path.join(workdir, 'source')
        for directory in (self.dataset_dir, os.path.join(self.dataset_dir, 'samples'), self.source_dir):
            os.makedirs(directory)
        self.assembly = SimpleNamespace(identifier='igh', sequence=ASSEMBLY_SEQUENCE, reference='GRCh38',
                                        chromosome='14', start=0, end=len(ASSEMBLY_SEQUENCE))
        self.addCleanup(shutil.rmtree, workdir)
        self.addCleanup(self.engine.dispose)
        self.addCleanup(self.session.close)

    def import_records(self, records):
        """Write a Digger annotation file and import it, returning everything the import printed."""
        annotation_file = os.path.join(self.source_dir, 'digger.csv')
        with open(annotation_file, 'w', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(ANNOTATION_COLUMNS))
            writer.writeheader()
            writer.writerows(records)

        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            process_digger_record(self.session, 'Human', self.assembly, self.dataset_dir, self.subject,
                                  annotation_file, None)
        return output.getvalue()

    def read_assembly_fasta(self):
        path = os.path.join(self.dataset_dir, 'samples', 'Human_igh.fasta')
        with open(path, encoding='utf-8') as handle:
            return handle.read()

    def test_a_gene_no_source_can_resolve_is_reported_once_and_its_record_skipped(self):
        # no Gene row backs any novel name, so find_or_assign_allele() reports the gene and returns nothing; the
        # record must be skipped rather than dereferencing that absence (issue #95)
        output = self.import_records([annotation_record(NOVEL_SEQ), annotation_record(REF_SEQ)])

        self.assertEqual(output.count('Error: gene'), 1, output)
        self.assertIn('gene IGHV3-20*1 not found', output)
        names = [sequence.name for sequence in self.session.query(Sequence).all()]
        self.assertEqual(names, ['IGHV3-20*1'], 'the unresolvable record must store no sequence')

    def test_a_record_after_an_unresolvable_gene_still_imports_and_links_to_the_subject(self):
        output = self.import_records([annotation_record(NOVEL_SEQ), annotation_record(REF_SEQ)])
        self.assertEqual(output.count('Error: gene'), 1, output)

        links = self.session.query(SampleSequence).all()
        self.assertEqual([(link.sequence.name, link.haplotype, link.haplo_count) for link in links],
                         [('IGHV3-20*1', 0, 1)])
        self.assertIs(links[0].sample, self.subject)
        self.assertEqual(self.reference_allele.appearances, 1)

        features = self.session.query(Feature).all()
        self.assertEqual({feature.name for feature in features}, {'IGHV3-20*1'})
        self.assertEqual(sorted(feature.feature for feature in features), ['CDS', 'gene', 'mRNA'])
        self.assertEqual([feature.start for feature in features], [1, 1, 1])

    def test_a_resolvable_gene_imports_the_novel_allele_rather_than_skipping(self):
        gene = Gene(name='IGHV3-20', type='IGHV', family='IGHV', locus_order=1, alpha_order=1,
                    pseudo_gene=False)
        self.session.add(gene)
        self.reference_allele.gene = gene
        self.session.flush()

        output = self.import_records([annotation_record(NOVEL_SEQ), annotation_record(REF_SEQ)])

        self.assertEqual(output.count('Error:'), 0, output)
        names = sorted(sequence.name for sequence in self.session.query(Sequence).all())
        self.assertEqual(names, ['IGHV3-20*1', 'IGHV3-20*1_g41a'], 'the novel allele must be stored')
        linked = sorted(link.sequence.name for link in self.session.query(SampleSequence).all())
        self.assertEqual(linked, names)

    def test_the_declared_sense_is_recorded_for_the_assembly_reference(self):
        # process_digger_record() is handed no sense of its own, so the first matching record supplies it and only one
        # reference may be created for a multi-record annotation file. The second record declares no CIRELLI match,
        # so it is skipped as a truncated alignment before any link write.
        output = self.import_records([annotation_record(REF_SEQ, sense='-', start_rev='57', end_rev='1'),
                                      annotation_record('', sense='-', cirelli_match='')])
        self.assertEqual(output.count('Error:'), 0, output)

        ref_seqs = self.session.query(RefSeq).all()
        self.assertEqual([(ref_seq.name, ref_seq.sense) for ref_seq in ref_seqs], [('igh', '-')])
        self.assertEqual(len(ref_seqs), 1, 'a reference is created once per annotation file')

        strands = {feature.strand for feature in self.session.query(Feature).all()}
        self.assertEqual(strands, {'-'})

        content = self.read_assembly_fasta()
        self.assertEqual(content.split('\n')[0], '>igh')
        self.assertIn(simple.reverse_complement(ASSEMBLY_SEQUENCE), content)

    def test_forward_sense_records_the_assembly_sequence_unaltered(self):
        output = self.import_records([annotation_record(REF_SEQ)])
        self.assertEqual(output.count('Error:'), 0, output)

        content = self.read_assembly_fasta()
        self.assertIn(ASSEMBLY_SEQUENCE, content)


if __name__ == '__main__':
    unittest.main()
