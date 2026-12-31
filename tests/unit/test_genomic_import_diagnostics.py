"""Diagnostic-message verification for db/genomic_maint import errors (issue #91).

Two error messages in the genomic importer name the wrong thing, sending an operator debugging a bad
metadata file at the wrong column or entity:

  1. create_subject() validates a *subject*'s sex, but its ImportException reads "study <name> sample
     <subject_id>: invalid sex: <value>" -- inherited from neighbours that validate samples.
  2. create_sample() parses row['collection_time_point_relative_unit'] as JSON ontology, yet reports a
     parse failure as "Error - template_amount_unit is not a valid ontology object: <e>" -- copy-paste
     from find_or_create_seqprotocol(), where the same text is correct because that function really does
     parse template_amount_unit.

Both messages land in build logs next to "Importing sample ..." lines, where the mismatch reads as a
data problem rather than a message bug. Neither string is depended on by any other module in this
repository (grep-verified), so correcting them changes operator-facing text only.

The two raise paths fire before any database access -- create_subject's sex check sits after only the
required-field and species checks, and create_sample's ontology parse is preceded only by its
required-field check -- so both functions can be called with None for the session and every lookup
object without reaching storage.
That keeps this suite independent of the file-based dataset fixtures in test_genomic_database_build.py;
the end-to-end build suite pins the corrected sex message at build level there.
"""

import unittest
from types import SimpleNamespace

from db.genomic_maint import ImportException, create_sample, create_subject, required_fields

# An ontology id carrying a colon, so the species parse succeeds silently and the raise under test is
# reached through the sex branch rather than through an unrelated warning or failure.
SPECIES_ONTOLOGY = '{"id": "http://purl.obolibrary.org/obo/NCBITaxon_9606", "label": "Homo sapiens"}'


def patient_row(subject_id='SUB99', sex='XBABLABLE'):
    """A metadata row carrying every required 'patient' column, with subject_id, sex and species set."""
    return {field: '' for field in required_fields['patient']} | {
        'subject_id': subject_id,
        'sex': sex,
        'species': SPECIES_ONTOLOGY,
    }


def sample_row():
    """A metadata row carrying every required 'sample' column with empty values."""
    return {field: '' for field in required_fields['sample']}


class SubjectSexMessageTests(unittest.TestCase):

    def test_invalid_sex_message_names_a_subject_not_a_sample(self):
        study = SimpleNamespace(study_name='SYN_P1')

        with self.assertRaises(ImportException) as raised:
            create_subject(None, study, 'SUB99', patient_row())

        message = str(raised.exception)
        # The entity validated is the subject: named by its id and by the word "subject".
        self.assertIn('study SYN_P1 subject SUB99: invalid sex: XBABLABLE', message)
        self.assertNotIn('sample', message, 'the subject-validation message must not borrow the sample label')


class SampleOntologyMessageTests(unittest.TestCase):

    def test_unparsable_collection_time_point_unit_message_names_that_column(self):
        row = sample_row()
        row['collection_time_point_relative_unit'] = 'not json'  # json.loads fails here

        with self.assertRaises(ImportException) as raised:
            create_sample(None, None, None, 'S1', None, None, None, row, '', '')

        message = str(raised.exception)
        # The column actually parsed is named, so the log points the operator at collection_time_point_...
        self.assertIn('Error - collection_time_point_relative_unit is not a valid ontology object: Expecting value:',
                      message)
        self.assertNotIn('template_amount_unit', message,
                         'the seqprotocol copy-paste must not name template_amount_unit here')


if __name__ == '__main__':
    unittest.main()
