"""Checks of the reverse-foldable (4,10) parents; no searches or remote calls."""
import copy
import json
import re
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import validate_reverse_fold_j4l10_parents as v


class ReverseCatalogueTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)/'archive'
        shutil.copytree(v.DEFAULT,self.root)
        self.cat = v.a.read(self.root/'parent_catalogue.json')

    def tearDown(self):
        self.tmp.cleanup()

    def entry(self,p):
        return copy.deepcopy(next(e for e in self.cat['codes'] if e['P']==p))

    def update(self,ref,obj):
        path=self.root/ref['path']
        path.write_text(json.dumps(obj,indent=2,sort_keys=True)+'\n')
        ref['sha256']=v.a.sha(path)

    def change_record(self,entry,mutate):
        record=v.a.read(self.root/entry['distance_record']['path'])
        mutate(record)
        self.update(entry['distance_record'],record)
        return record

    def test_all_33_and_status_counts(self):
        self.assertEqual(v.validate_catalogue(self.root),33)
        self.assertEqual(self.cat['counts'],dict(total=33,exact=20,bounded=0,upper_bound_only=13))

    def test_fold_upper_bound_is_the_lighter_fold_witness(self):
        """The folded parent witness beats the source's folded witness at P61
        (28 against 34); at P27 the source witness is lighter (14 against 16)."""
        for p, expected in ((61, 28), (73, 34), (85, 32), (27, 14), (40, 20)):
            record = v.a.read(self.root/self.entry(p)['distance_record']['path'])
            self.assertEqual(record['fold_upper_bound'], expected)
        self.assertEqual(v.validate_catalogue(self.root), 33)

    def test_wrong_fold_upper_bound_rejected(self):
        entry = self.entry(61)
        self.change_record(entry, lambda r: r.update(fold_upper_bound=27))
        with self.assertRaisesRegex(ValueError, 'fold upper bound'):
            v.validate_case(self.root, entry)

    def test_missing_fold_upper_bound_rejected(self):
        entry = self.entry(73)
        self.change_record(entry, lambda r: r.pop('fold_upper_bound'))
        with self.assertRaises((ValueError, KeyError)):
            v.validate_case(self.root, entry)

    def test_p40_exact22_rests_on_a_checked_weight22_witness(self):
        """P40 is exact because a checked weight-22 logical meets the archived
        lower bound 22, not because the cutoff-22 exclusion was completed."""
        entry = self.entry(40)
        record = v.a.read(self.root/entry['distance_record']['path'])
        self.assertEqual((record['status'],record['lower_bound'],
                          record['upper_bound'],record['exact_distance']),
                         ('exact',22,22,22))
        self.assertEqual(record['witness']['weight'],22)
        self.assertEqual(record['lower_evidence']['kind'],'archived_prior22')
        v.validate_case(self.root,entry)

    def change_fold(self,mutate):
        entry=self.entry(40); ref=entry['fold_distance_record']
        record=v.a.read(self.root/ref['path']); mutate(record); self.update(ref,record)
        return entry

    def test_p40_fold_is_exact_20_by_the_cutoff19_audit(self):
        entry=self.entry(40)
        self.assertEqual(entry['fold_distance'],dict(n=200,k=43,status='exact',
                                                     lower_bound=20,upper_bound=20,exact_distance=20))
        v.validate_case(self.root,entry)

    def test_fold_record_for_another_parent_is_rejected(self):
        entry=self.change_fold(lambda r:r['code'].update(code_sha256='0'*64))
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def test_fold_witness_that_is_not_a_logical_is_rejected(self):
        def mutate(r):
            w=r['audit']['witnesses'][0]; w['parent_support']=w['parent_support'][1:]
        entry=self.change_fold(mutate)
        with self.assertRaisesRegex(ValueError,'witness|syndrome'): v.validate_case(self.root,entry)

    def test_fold_witness_weight_must_match_the_upper_bound(self):
        def mutate(r):
            r['upper_bound']=r['exact_distance']=19; r['audit']['folded_upper_bound']=19
        entry=self.change_fold(mutate)
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def test_fold_audit_with_remaining_work_is_rejected(self):
        entry=self.change_fold(lambda r:r['audit'].update(remaining_prefixes=1))
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def test_fold_lower_bound_must_follow_from_the_cutoff(self):
        entry=self.change_fold(lambda r:r['audit'].update(cutoff=18))
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def test_fold_search_must_use_the_parent_exact_distance(self):
        entry=self.change_fold(lambda r:r['audit'].update(parent_lower_bound_used=24))
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def test_catalogued_fold_distance_must_match_its_record(self):
        entry=self.entry(40); entry['fold_distance']['exact_distance']=21
        with self.assertRaisesRegex(ValueError,'fold'): v.validate_case(self.root,entry)

    def change_summary(self,p,mutate):
        entry=self.entry(p); self.change_record(entry,lambda r:mutate(r['lower_summary']))
        return entry

    def test_improved_upper_witnesses_keep_lower_bound_unknown(self):
        for p,new in ((61,28),(73,38),(85,32)):
            entry=self.entry(p); v.validate_case(self.root,entry)
            record=v.a.read(self.root/entry['distance_record']['path'])
            self.assertLessEqual(record['upper_bound'],new)
            self.assertIsNone(record['lower_bound'])
            self.assertIsNone(record['exact_distance'])
            self.assertEqual(record['status'],'upper_bound_only')

    def test_missing_root_is_rejected(self):
        entry=self.change_summary(32,lambda s:s['covered_roots'].pop())
        with self.assertRaisesRegex(ValueError,'root coverage'): v.validate_case(self.root,entry)

    def test_skipped_odd_weight_needs_the_parity_rule(self):
        entry=self.change_summary(40,lambda s:s.update(kernel_even_weight=False))
        with self.assertRaisesRegex(ValueError,'parity'): v.validate_case(self.root,entry)

    def test_wrong_cutoff_is_rejected(self):
        entry=self.change_summary(32,lambda s:s.update(searched_max_weight=17))
        with self.assertRaisesRegex(ValueError,'cutoff'): v.validate_case(self.root,entry)

    def test_unfinished_search_is_rejected(self):
        for change in (dict(complete=False),dict(found=True)):
            entry=self.change_summary(32,lambda s:s.update(change))
            with self.assertRaisesRegex(ValueError,'Nonterminal'): v.validate_case(self.root,entry)

    def test_p40_needs_every_archived_task(self):
        entry=self.change_summary(40,lambda s:s.update(completed_tasks=285))
        with self.assertRaisesRegex(ValueError,'P40 task coverage'): v.validate_case(self.root,entry)

    def test_root_merge_input_pin(self):
        entry=self.entry(29)
        self.change_record(entry,lambda r:r['lower_evidence'].update(input_cpm_sha256='0'*64))
        with self.assertRaisesRegex(ValueError,'input mismatch'): v.validate_case(self.root,entry)

    def test_evidence_reference_must_be_external_and_digest_named(self):
        for change in (dict(path='distance/x.json'),dict(sha256='0'*63)):
            entry=self.entry(32)
            self.change_record(entry,lambda r:r['lower_evidence']['results'][0].update(change))
            with self.assertRaisesRegex(ValueError,'external evidence'): v.validate_case(self.root,entry)

    def test_validation_does_not_open_evidence(self):
        original=v.a.read
        def guarded(path):
            self.assertNotIn('evidence',Path(path).resolve().relative_to(self.root.resolve()).parts)
            return original(path)
        with patch.object(v.a,'read',side_effect=guarded):
            self.assertEqual(v.validate_catalogue(self.root),33)

    def test_markdown_links_cover_all_parents(self):
        table=(self.root/'PARENTS.md').read_text()
        for entry in self.cat['codes']:
            self.assertIn('('+entry['parent_cpm']['path']+')',table)

    def test_parent_and_fold_are_not_confused(self):
        entry=self.entry(22); code=v.a.read(self.root/entry['definition']['path'])
        self.assertEqual((entry['n'],entry['k'],entry['distance']['exact_distance']),(220,50,16))
        self.assertEqual((code['source_folded_entry']['n'],code['source_folded_entry']['k'],
                          code['source_folded_entry']['d_ub']),(110,25,13))

    def test_invalid_involution(self):
        entry=self.entry(32); code=v.a.read(self.root/entry['definition']['path'])
        code['reverse_involution']['permutation_sheet_major'][0]=0
        self.update(entry['definition'],code)
        with self.assertRaisesRegex(ValueError,'involution'): v.validate_case(self.root,entry)

    def test_zero_is_not_a_logical(self):
        entry=self.entry(85)
        self.change_record(entry,lambda r:r.update(witness=dict(support=[],weight=0)))
        with self.assertRaisesRegex(ValueError,'witness'): v.validate_case(self.root,entry)

    def test_current_p85_weight32_is_not_period17_repetition(self):
        record=v.a.read(self.root/self.entry(85)['distance_record']['path'])
        sites=set(record['witness']['support'])
        self.assertEqual(len(sites),32)
        self.assertFalse(all(10*((q//10+17)%85)+q%10 in sites for q in sites))

    def test_missing_p29_shard(self):
        entry=self.entry(29)
        self.change_record(entry,lambda r:r['lower_evidence']['results'].pop())
        with self.assertRaisesRegex(ValueError,'root shard'): v.validate_case(self.root,entry)

    def test_upper_bound_cannot_be_promoted_to_exact(self):
        entry=self.entry(85)
        self.change_record(entry,lambda r:r.update(status='exact',lower_bound=64,exact_distance=64))
        with self.assertRaisesRegex(ValueError,'Unsupported lower-bound'): v.validate_case(self.root,entry)

    def test_p40_interval_cannot_be_promoted_to_exact(self):
        entry=self.entry(40)
        self.change_record(entry,lambda r:r.update(status='exact',exact_distance=24))
        with self.assertRaisesRegex(ValueError,'incorrectly made exact'): v.validate_case(self.root,entry)

    def test_checksum_coverage(self):
        path=self.root/'SHA256SUMS'
        path.write_text('\n'.join(path.read_text().splitlines()[1:])+'\n')
        with self.assertRaisesRegex(ValueError,'[Cc]hecksum coverage'): v.validate_catalogue(self.root)

    def test_no_private_machine_paths(self):
        for path in self.root.rglob('*.json'):
            value=path.read_text()
            self.assertIsNone(re.search(r'"/[^"\s]*/',value),str(path))


if __name__=='__main__':
    unittest.main()
