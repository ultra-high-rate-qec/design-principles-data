"""Tests for the J4L10 plain-fold catalogue, validated without local evidence."""
import copy
import json
import re
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

from catalogue_files import data_files
import validate_plain_fold_j4l10 as v

a = v.a


class ArchiveTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalogue = a.read(v.DEFAULT/'catalogue.json')

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)/'portable'
        shutil.copytree(v.DEFAULT, self.root, ignore=shutil.ignore_patterns('evidence'))
        self.row = copy.deepcopy(next(r for r in self.catalogue['codes']
                                     if r['task_id'] == 'plain_v4_rows_p22_f2_arm15_c0'))
        self.dist = a.read(self.root/self.row['distance_record']['path'])

    def rewrite(self, ref, value):
        path = self.root/ref['path']
        path.write_text(json.dumps(value))
        ref['sha256'] = a.sha(path)

    def test_all_records_validate_without_evidence(self):
        self.assertFalse((self.root/'evidence').exists())
        self.assertEqual(v.validate_catalogue(self.root), 33)

    def test_counts_and_selected_p26(self):
        self.assertEqual(sum(r['distance_status'] == 'exact' for r in self.catalogue['codes']), 10)
        selected = [r for r in self.catalogue['codes'] if r['P'] == 26 and r['selected']]
        self.assertEqual([(r['task_id'], r['d']) for r in selected], [('plain_v12_p26_cb6c4dfd1c4c', 14)])
        self.assertTrue(all(r['d'] is None for r in self.catalogue['codes'] if r['distance_status'] == 'bounded'))
        self.assertEqual(len({r['P'] for r in self.catalogue['codes']}), 26)

    def test_false_exact_status_rejected(self):
        self.dist['status'] = 'exact'
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, 'exact claim'):
            v.validate_case(self.root, self.row)

    def test_only_summary_records_accepted(self):
        self.dist['schema'] = 'plain-folded-pp-distance-record-v2'
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, 'summary'):
            v.validate_case(self.root, self.row)

    def test_zero_witness_rejected(self):
        self.dist['folded_witness'] = dict(parent_support=[], x=[], z=[])
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, 'nontrivial'):
            v.validate_case(self.root, self.row)

    def test_altered_sparse_check_rejected(self):
        code = a.read(self.root/self.row['definition']['path'])
        code['checks'][0]['x'] = []
        self.rewrite(self.row['definition'], code)
        with self.assertRaisesRegex(ValueError, 'sparse checks'):
            v.validate_case(self.root, self.row)

    def test_trivial_involution_rejected(self):
        with self.assertRaisesRegex(ValueError, 'plain involution'):
            v.load_case(self.root/self.row['parent_cpm']['path'], dict(sigma=list(range(10)), B=[0]*10))

    def test_y_counts_once(self):
        x, z = a.fold(3, [0], [1, 0])
        self.assertEqual((x, z, a.popcount(x | z)), (1, 1, 1))

    def test_portable_paths_and_checksum_coverage(self):
        for path in data_files(self.root):
            if path.suffix != '.json':
                continue
            self.assertIsNone(re.search(r'"/[^"\s]*/', path.read_text()), str(path))
        (self.root/'unindexed.json').write_text('{}')
        with self.assertRaisesRegex(ValueError, 'Checksum coverage'):
            v.validate_catalogue(self.root)

    def test_summary_scope_required(self):
        catalogue = a.read(self.root/'catalogue.json')
        catalogue['evidence_level'] = 'full_replay'
        (self.root/'catalogue.json').write_text(json.dumps(catalogue))
        with patch.object(v.a, 'checksums'):
            with self.assertRaisesRegex(ValueError, 'validation scope'):
                v.validate_catalogue(self.root)

    def test_every_ignored_evidence_directory_excluded(self):
        for name in ('evidence', 'runs', 'proofs'):
            (self.root/name).mkdir()
            (self.root/name/'local-only.json').write_text('not a shared JSON record')
        local = {'evidence', 'runs', 'proofs'}
        self.assertFalse(any(local & set(p.relative_to(self.root).parts) for p in data_files(self.root)))

    def test_local_evidence_excluded_from_shared_checksums(self):
        (self.root/'evidence').mkdir()
        (self.root/'evidence/local-only.json').write_text('not a shared JSON record')
        self.assertFalse(any('evidence' in p.relative_to(self.root).parts for p in data_files(self.root)))
        v.a.checksums(self.root)

    def test_new_parent_distances_and_distinct_old_matrices(self):
        by_id = {r['task_id']: r for r in self.catalogue['codes']}
        for new, old, lower, old_parent_lower in (
            ('plain_v12_p34_2756d71f804d', 'plain_v5_p34_c0', 16, 16),
            ('plain_v7_norm_p48_960dc04f69c4', 'plain_v7_norm_p48_0c3cf541ce41', 10, 16)):
            current, previous = by_id[new], by_id[old]
            self.assertNotEqual(current['parent_cpm']['sha256'], previous['parent_cpm']['sha256'])
            self.assertTrue(current['selected'])
            self.assertFalse(previous['selected'])
            self.assertEqual((current['lower_bound'], current['upper_bound'], current['d']), (lower, 18, None))
            dist = a.read(self.root/current['distance_record']['path'])
            before = a.read(self.root/previous['distance_record']['path'])
            self.assertEqual(dist['parent']['exact_distance'], 20)
            self.assertEqual(before['parent']['lower_bound'], old_parent_lower)

    def test_p52_p88_parameters_and_selection(self):
        by_id = {r['task_id']: r for r in self.catalogue['codes']}
        for name, bounds, parent, selected in (
            ('plain_v21_p52_4079485120b4', (18, 20), (24, 24), True),
            ('plain_v21_p52_26de124cca4f', (12, 20), (24, 24), False),
            ('plain_v21_p88_7c50e59ac948', (13, 32), (26, 32), True)):
            row = by_id[name]
            self.assertEqual((row['lower_bound'], row['upper_bound']), bounds)
            self.assertEqual(row['selected'], selected)
            self.assertIsNone(row['d'])
            dist = a.read(self.root/row['distance_record']['path'])
            self.assertEqual((dist['parent']['lower_bound'], dist['parent']['upper_bound']), parent)

    def test_p52b_y_symbol_weight_not_parent_weight(self):
        row = next(r for r in self.catalogue['codes'] if r['task_id'] == 'plain_v21_p52_26de124cca4f')
        dist = a.read(self.root/row['distance_record']['path'])
        w = dist['folded_witness']
        self.assertEqual(len(w['parent_support']), 32)
        self.assertEqual(len(set(w['x']) & set(w['z'])), 12)
        self.assertEqual(len(set(w['x']) | set(w['z'])), 20)

    def mutate_summary(self, edit, message):
        edit(self.dist['audit_summary'])
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, message):
            v.validate_case(self.root, self.row)

    def test_wrong_physical_binding_rejected(self):
        self.mutate_summary(lambda s: s.update(fold_map_sha256='0'*64), 'physical binding')

    def test_inconsistent_summary_bounds_rejected(self):
        self.mutate_summary(lambda s: s['reported_bounds'].update(folded=[99, 99]), 'bounds mismatch')

    def test_cannot_claim_local_distance_proof(self):
        self.mutate_summary(lambda s: s.update(full_evidence_included=True), 'bundled proof')

    def test_malformed_external_digest_rejected(self):
        self.mutate_summary(lambda s: s['external_artifacts'][0].update(sha256='invalid'), 'audit identifier')

    def test_missing_external_audit_identifier_rejected(self):
        self.mutate_summary(lambda s: s.update(external_artifacts=[]), 'audit identifier')

    def test_missing_folded_audit_rejected(self):
        self.mutate_summary(lambda s: s.update(external_artifacts=[
            x for x in s['external_artifacts'] if x['role'] != 'folded_exclusion']), 'folded-audit identifier')

    def test_dangling_local_evidence_reference_rejected(self):
        self.dist['parent_exclusion'] = dict(path='evidence/unshared.json', sha256='0'*64)
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, 'local-only evidence'):
            v.validate_case(self.root, self.row)

    def test_wrong_distance_schema_rejected(self):
        self.dist['schema'] = 'unreviewed-summary'
        self.rewrite(self.row['distance_record'], self.dist)
        with self.assertRaisesRegex(ValueError, 'Unsupported distance schema'):
            v.validate_case(self.root, self.row)


if __name__ == '__main__':
    unittest.main(verbosity=2)
