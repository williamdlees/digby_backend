import unittest
from unittest.mock import patch

from sqlalchemy import create_engine
from sqlalchemy.orm import sessionmaker

from tests.support import load_app

backend = load_app()

from api.genomic import genomic  # noqa: E402
from api.vdjbase import vdjbase  # noqa: E402
from db.genomic_airr_model import DataPro as GenomicDataPro, SeqProtocol as GenomicSeqProtocol  # noqa: E402
from db.genomic_airr_model import Patient as GenomicPatient, Sample as GenomicSample  # noqa: E402
from db.genomic_airr_model import Study as GenomicStudy, TissuePro as GenomicTissuePro  # noqa: E402
from db.genomic_db import Base as GenomicBase  # noqa: E402
from db.vdjbase_airr_model import DataPro, Patient, Sample, SeqProtocol, Study, TissuePro  # noqa: E402
from db.vdjbase_model import Base as RepertoireBase  # noqa: E402


class Dataset:
    description = 'Test dataset'
    taxid = 9606

    def __init__(self, base):
        self.engine = create_engine('sqlite://')
        base.metadata.create_all(self.engine)
        self.session = sessionmaker(bind=self.engine)()

    def seed(self, patient_model, sample_model, study_model, tissue_model, seq_model, data_model, repertoire):
        study = study_model(study_name='P1')
        tissue = tissue_model(tissue_label='blood')
        if repertoire:
            tissue.sub_cell_type = 'B cell'
        seq_protocol, data_pro = seq_model(), data_model()
        self.session.add_all([study, tissue, seq_protocol, data_pro])
        self.session.flush()
        patient = patient_model(
            study_id=study.id, sex='female', disease_diagnosis_label='healthy', ethnicity='European')
        self.session.add_all([patient, patient_model(study_id=study.id)])
        self.session.flush()
        self.session.add(sample_model(
            sample_name='S1', study_id=study.id, patient_id=patient.id, tissue_pro_id=tissue.id,
            seq_protocol_id=seq_protocol.id, data_pro_id=data_pro.id))
        self.session.commit()

    def get_session(self):
        return self.session

    def close(self):
        self.session.close()
        self.engine.dispose()


class DatasetInfoTests(unittest.TestCase):
    def setUp(self):
        self.client = backend.app.test_client()

    def dataset(self, base, patient, sample, study, tissue, seq, data, repertoire):
        dataset = Dataset(base)
        self.addCleanup(dataset.close)
        dataset.seed(patient, sample, study, tissue, seq, data, repertoire)
        return dataset

    def test_repertoire_counts_are_json_arrays(self):
        dataset = self.dataset(RepertoireBase, Patient, Sample, Study, TissuePro, SeqProtocol, DataPro, True)
        with patch.object(vdjbase, 'vdjbase_dbs', {'Human': {'IGH': dataset}}):
            response = self.client.get('/api/repseq/dataset_info/Human/IGH')

        self.assertEqual(response.status_code, 200)
        data = response.get_json()
        self.assertEqual(data['total_subjects'], 2)
        self.assertEqual(data['total_samples'], 1)
        self.assertEqual(data['sex_count'], [['female', 1], [None, 0]])
        self.assertEqual(data['study_count'], [['P1', 1]])
        self.assertEqual(data['condition_count'], [['healthy', 1], [None, 0]])
        self.assertEqual(data['celltype_count'], [['B cell', 1]])
        self.assertEqual(data['tissue_count'], [['blood', 1]])
        self.assertEqual(data['studies'][0]['subjects_in_vdjbase'], 2)
        self.assertEqual(data['studies'][0]['samples_in_vdjbase'], 1)

    def test_genomic_counts_are_json_arrays(self):
        dataset = self.dataset(GenomicBase, GenomicPatient, GenomicSample, GenomicStudy, GenomicTissuePro,
                               GenomicSeqProtocol, GenomicDataPro, False)
        with patch.object(genomic, 'genomic_dbs', {'Human': {'IGH': dataset}}):
            response = self.client.get('/api/genomic/dataset_info/Human/IGH')

        self.assertEqual(response.status_code, 200)
        data = response.get_json()
        self.assertEqual(data['total_subjects'], 2)
        self.assertEqual(data['total_samples'], 1)
        self.assertEqual(data['sex_count'], [['female', 1], [None, 0]])
        self.assertEqual(data['study_count'], [['P1', 1]])
        self.assertEqual(data['condition_count'], [['healthy', 1], ['Unreported', 1]])
        self.assertEqual(data['ethnicity'], [['European', 1], [None, 0]])
        self.assertEqual(data['celltype_count'], 0)
        self.assertEqual(data['tissue_count'], [['blood', 1]])
        self.assertEqual(data['studies'][0]['subjects_in_vdjbase'], 2)
        self.assertEqual(data['studies'][0]['samples_in_vdjbase'], 1)


if __name__ == '__main__':
    unittest.main()
