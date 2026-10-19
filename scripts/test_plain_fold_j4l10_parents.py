import copy
from pathlib import Path
import unittest
from unittest.mock import patch
import validate_plain_fold_j4l10_parents as v

ROOT = v.DEFAULT


class ArchiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalogue = v.read(ROOT / 'parent_catalogue.json')
        cls.entry = next(e for e in cls.catalogue['codes'] if e['P'] == 78)
        cls.path = v.referenced(ROOT, cls.entry['record'])
        cls.record = v.read(cls.path)
        cls.case = v.audit(ROOT, cls.record)

    def test_full_archive(self):
        rows = v.validate(ROOT)
        self.assertEqual(len(rows), 19)
        self.assertEqual(sum(r['distance_status'] == 'exact' for r in rows), 18)

    def test_duplicate_and_invalid_witness_coordinates(self):
        for support in ([0, 0], [-1], [self.case['n']]):
            with self.assertRaises(ValueError):
                v.vector(support, self.case['n'])

    def test_bad_parity_and_incomplete_root(self):
        raw = v.external(self.record['lower_exclusion_records'][0])
        for name in ('incomplete', 'wrong_input', 'wrong_cutoff'):
            bad = copy.deepcopy(raw)
            if name == 'incomplete':
                bad['complete'] = False
            elif name == 'wrong_cutoff':
                bad['max_weight'] = 17
            else:
                bad['instance'] = 'another_matrix'
            with self.assertRaises(ValueError):
                v.verify_exclusion(bad, self.case, self.record, 19)
        for rows in ([], self.record['kernel_even_weight_rows'][1:]):
            with self.assertRaisesRegex(ValueError, 'even-normalizer'):
                v.even_weight_kernel(self.case, rows)

    def test_evidence_reference_must_be_external_and_digest_named(self):
        for change in (dict(path='records/x.json'), dict(sha256='0' * 63)):
            with self.assertRaisesRegex(ValueError, 'external evidence'):
                v.external(dict(self.record['lower_exclusion_records'][0], **change))

    def test_validation_does_not_open_evidence(self):
        original = v.read
        def guarded(path):
            self.assertNotIn('evidence', Path(path).relative_to(ROOT).parts)
            return original(path)
        with patch.object(v, 'read', side_effect=guarded):
            self.assertEqual(len(v.validate(ROOT)), 19)

    def test_missing_global_root_rejected(self):
        modified = copy.deepcopy(self.record)
        modified['lower_exclusion_records'].pop()
        original = v.read
        def altered(path):
            return modified if path == self.path else original(path)
        with patch.object(v, 'read', side_effect=altered):
            with self.assertRaisesRegex(ValueError, 'Missing/duplicate'):
                v.validate_record(ROOT, self.entry)

    def test_pending_case_is_not_exact(self):
        row = next(e for e in self.catalogue['codes'] if e['P'] == 74)
        record = v.validate_record(ROOT, row)
        self.assertEqual((record['lower_bound'], record['upper_bound']), (18, 20))
        self.assertEqual(record['unfinished_next_cutoff']['unresolved_roots'], [0, 1, 2, 3])


if __name__ == '__main__':
    unittest.main()
