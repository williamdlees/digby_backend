"""Genomic association writes, metadata and deletion on disposable databases."""

import subprocess
import sys
import unittest

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from db.genomic_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro
from db.genomic_db import Base, Feature, SampleSequence, Sequence, SequenceFeature
from db.genomic_db_functions import link_sequence_to_feature


class GenomicRelationshipTests(unittest.TestCase):
    def setUp(self):
        self.engine = create_engine('sqlite://')
        Base.metadata.create_all(self.engine)
        self.session = sessionmaker(bind=self.engine)()
        study = Study(study_name='study')
        self.sample = Sample(
            sample_name='sample', study=study, patient=Patient(study=study),
            seq_protocol=SeqProtocol(), tissue_pro=TissuePro(), data_pro=DataPro())
        self.sequence = Sequence(name='IGHV1*01', appearances=0)
        self.feature = Feature(name='region')
        self.session.add_all([self.sample, self.sequence, self.feature])
        self.addCleanup(self.engine.dispose)
        self.addCleanup(self.session.close)

    def test_mapper_configuration_has_no_relationship_overlap_warnings(self):
        script = """
import warnings
from sqlalchemy.exc import SAWarning
from sqlalchemy.orm import configure_mappers
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter('always', SAWarning)
    import db.genomic_airr_model
    configure_mappers()
overlaps = [str(w.message) for w in caught
            if issubclass(w.category, SAWarning) and 'conflicts with relationship' in str(w.message)]
assert not overlaps, '\\n'.join(overlaps)
"""
        result = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_model_imports_do_not_use_deprecated_sqlalchemy_apis(self):
        script = """
import warnings
from sqlalchemy.exc import SADeprecationWarning
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter('always', SADeprecationWarning)
    import db.genomic_db, db.qtl_model, db.vdjbase_model
deprecated = [str(w.message) for w in caught if issubclass(w.category, SADeprecationWarning)]
assert not deprecated, '\\n'.join(deprecated)
"""
        result = subprocess.run([sys.executable, '-c', script], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_sample_collection_writes_share_association_metadata_and_remove_only_link(self):
        self.sample.sequences.append(self.sequence)
        link = self.sample.sequence_associations[0]
        link.haplotype = 'h1'
        link.haplo_count = 1
        self.assertEqual(list(self.sequence.samples), [self.sample])
        self.assertIs(self.sequence.sample_associations[0], link)
        self.session.commit()
        self.session.expire_all()

        self.assertEqual(self.session.query(SampleSequence).one().haplotype, 'h1')
        self.assertEqual(list(self.sample.sequences), [self.sequence])
        self.sample.sequences.remove(self.sequence)
        self.session.commit()
        self.assertEqual(self.session.query(SampleSequence).count(), 0)
        self.assertIsNotNone(self.session.get(Sample, self.sample.id))
        self.assertIsNotNone(self.session.get(Sequence, self.sequence.id))

    def test_feature_collection_writes_and_direct_link_deletion_keep_endpoints(self):
        self.sequence.features.append(self.feature)
        link = self.sequence.feature_associations[0]
        self.assertEqual(list(self.feature.sequences), [self.sequence])
        self.assertIs(self.feature.sequence_associations[0], link)
        self.session.commit()
        self.session.delete(link)
        self.session.commit()

        self.assertEqual(self.session.query(SequenceFeature).count(), 0)
        self.assertIsNotNone(self.session.get(Sequence, self.sequence.id))
        self.assertIsNotNone(self.session.get(Feature, self.feature.id))

    def test_repeated_pending_feature_link_keeps_distinct_features(self):
        other_feature = Feature(name=self.feature.name)
        self.session.add(other_feature)

        link_sequence_to_feature(self.sequence, self.feature)
        link_sequence_to_feature(self.sequence, self.feature)
        link_sequence_to_feature(self.sequence, other_feature)
        self.session.commit()

        links = self.session.query(SequenceFeature).all()
        self.assertEqual(len(links), 2)
        self.assertEqual({link.feature_id for link in links}, {self.feature.id, other_feature.id})

    def test_repeated_persisted_feature_link_is_not_inserted_again(self):
        link_sequence_to_feature(self.sequence, self.feature)
        self.session.commit()
        self.session.expire_all()

        link_sequence_to_feature(self.sequence, self.feature)
        self.session.commit()

        self.assertEqual(self.session.query(SequenceFeature).count(), 1)

    def test_association_object_metadata_and_deletion_keep_endpoints(self):
        link = SampleSequence(sample=self.sample, sequence=self.sequence, haplotype='h2', haplo_count=2)
        self.session.add(link)
        self.session.commit()
        self.assertEqual(list(self.sample.sequences), [self.sequence])
        self.assertEqual(self.session.query(SampleSequence).one().haplo_count, 2)

        self.session.delete(link)
        self.session.commit()
        self.assertEqual(self.session.query(SampleSequence).count(), 0)
        self.assertIsNotNone(self.session.get(Sample, self.sample.id))
        self.assertIsNotNone(self.session.get(Sequence, self.sequence.id))

    def test_reverse_collections_can_add_and_remove_links(self):
        self.sequence.samples.append(self.sample)
        self.feature.sequences.append(self.sequence)
        self.session.commit()
        self.assertEqual(list(self.sample.sequences), [self.sequence])
        self.assertEqual(list(self.sequence.features), [self.feature])

        self.sequence.samples.remove(self.sample)
        self.feature.sequences.remove(self.sequence)
        self.session.commit()
        self.assertEqual(self.session.query(SampleSequence).count(), 0)
        self.assertEqual(self.session.query(SequenceFeature).count(), 0)
        self.assertIsNotNone(self.session.get(Sample, self.sample.id))
        self.assertIsNotNone(self.session.get(Sequence, self.sequence.id))
        self.assertIsNotNone(self.session.get(Feature, self.feature.id))

    def test_deleting_sequence_removes_links_but_not_sample_or_feature(self):
        self.sample.sequences.append(self.sequence)
        self.sequence.features.append(self.feature)
        self.session.commit()
        sample_id, feature_id = self.sample.id, self.feature.id
        self.session.delete(self.sequence)
        self.session.commit()

        self.assertEqual(self.session.query(SampleSequence).count(), 0)
        self.assertEqual(self.session.query(SequenceFeature).count(), 0)
        self.assertIsNotNone(self.session.get(Sample, sample_id))
        self.assertIsNotNone(self.session.get(Feature, feature_id))

    def test_deleting_sample_and_feature_keeps_sequence(self):
        self.sample.sequences.append(self.sequence)
        self.sequence.features.append(self.feature)
        self.session.commit()
        sequence_id = self.sequence.id
        self.session.delete(self.sample)
        self.session.delete(self.feature)
        self.session.commit()

        self.assertEqual(self.session.query(SampleSequence).count(), 0)
        self.assertEqual(self.session.query(SequenceFeature).count(), 0)
        self.assertIsNotNone(self.session.get(Sequence, sequence_id))


if __name__ == '__main__':
    unittest.main()
