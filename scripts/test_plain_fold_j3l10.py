"""Tamper tests: invalid algebra or coverage is rejected after the hashes are refreshed."""
import copy
import json
import re
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
import validate_plain_fold_j3l10 as audit
import validate_plain_fold_families as families


class J3L10Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls): cls.cat=audit.a.read(audit.DEFAULT/'catalogue.json')

    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory(); self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name)/'data'; shutil.copytree(audit.DEFAULT,self.root)
        self.entry=copy.deepcopy(next(r for r in self.cat['codes'] if r['task_id']=='plain_j3l10_topology_p100_k404_strict'))

    def rewrite(self,ref,value):
        path=self.root/ref['path']; path.write_text(json.dumps(value)); ref['sha256']=audit.a.sha(path)

    def change_distance(self,edit):
        dist=audit.a.read(self.root/self.entry['distance_record']['path'])
        edit(dist); self.rewrite(self.entry['distance_record'],dist)

    def change_bundle(self,edit):
        self.change_distance(lambda dist:edit(dist['folded_exclusion']['summary']))

    def change_raw(self,edit):
        self.change_bundle(lambda bundle:edit(bundle['pieces'][0]['result']['summary']))

    def test_all_25_and_16_selected(self):
        self.assertEqual(audit.validate_catalogue(),25)
        self.assertEqual(sum(r['selected'] for r in self.cat['codes']),16)

    def test_families_separate_and_distance_status_explicit(self):
        self.assertEqual(families.validate_catalogue(),78)
        cat=audit.a.read(families.DEFAULT/'catalogue.json')
        self.assertEqual([(f['J'],f['L'],f['exact_count'],f['bounded_count']) for f in cat['families']],
                         [(3,8,16,0),(3,10,25,0),(4,10,10,23),(4,12,1,3)])

    def test_same_parameters_do_not_merge_realizations(self):
        rows=[r for r in self.cat['codes'] if (r['n'],r['k'])==(500,202)]
        self.assertEqual(sorted(r['d'] for r in rows),[8,14,14])
        self.assertEqual(len({r['parent_cpm']['sha256'] for r in rows}),3)
        self.assertEqual(sum(r['selected'] for r in rows),1)

    def test_missing_piece_rejected(self):
        def edit(b): b['pieces'].pop(); b['required_pieces']-=1
        self.change_bundle(edit)
        with self.assertRaisesRegex(ValueError,'root partition'): audit.validate_case(self.root,self.entry)

    def test_duplicate_piece_rejected(self):
        self.change_bundle(lambda b:b['pieces'].__setitem__(1,copy.deepcopy(b['pieces'][0])))
        with self.assertRaisesRegex(ValueError,'root partition'): audit.validate_case(self.root,self.entry)

    def test_incomplete_root_coverage_rejected(self):
        def edit(r): r['completed_root_actions'].pop(); r['completed_root_count']-=1
        self.change_raw(edit)
        with self.assertRaisesRegex(ValueError,'Incomplete root coverage'): audit.validate_case(self.root,self.entry)

    def test_timeout_not_exclusion(self):
        self.change_bundle(lambda b:b['pieces'][0]['receipt'].update(status='timeout_no_bound'))
        with self.assertRaisesRegex(ValueError,'Nonterminal'): audit.validate_case(self.root,self.entry)

    def test_wrong_parent_floor_rejected(self):
        self.change_raw(lambda r:r.update(parent_distance=16))
        with self.assertRaisesRegex(ValueError,'parent_distance'): audit.validate_case(self.root,self.entry)

    def test_wrong_involution_pin_rejected(self):
        self.change_bundle(lambda b:b['input_sha256'].update({'pi.txt':'0'*64}))
        with self.assertRaisesRegex(ValueError,'involution'): audit.validate_case(self.root,self.entry)

    def test_same_size_other_realization_rejected(self):
        self.change_bundle(lambda b:b.update(source_case_id='main_p100_k404_strict'))
        with self.assertRaisesRegex(ValueError,'another realization'): audit.validate_case(self.root,self.entry)

    def test_mismatched_build_receipt_rejected(self):
        self.change_bundle(lambda b:b['pieces'][0]['receipt'].update(build_manifest_sha256='0'*64))
        with self.assertRaisesRegex(ValueError,'provenance'): audit.validate_case(self.root,self.entry)

    def test_explicit_checks_reconstructed(self):
        code=audit.a.read(self.root/self.entry['definition']['path'])
        code['checks'][0]['x']=[]; self.rewrite(self.entry['definition'],code)
        with self.assertRaisesRegex(ValueError,'checks do not reconstruct'): audit.validate_case(self.root,self.entry)

    def test_parent_parity_certificate_replayed(self):
        self.change_distance(lambda d:d['parent_exclusion']['summary'].update(kernel_even_weight_rows=[]))
        with self.assertRaisesRegex(ValueError,'parity certificate'): audit.validate_case(self.root,self.entry)

    def test_evidence_reference_must_be_external_digest_and_summary(self):
        for key,change in (('parent_exclusion',dict(path='distance/x.json')),('provenance',dict(sha256='0'*63)),
                           ('folded_exclusion',dict(summary=None))):
            self.setUp()
            self.change_distance(lambda d:d[key].update(change))
            with self.assertRaisesRegex(ValueError,'external evidence'): audit.validate_case(self.root,self.entry)

    def test_validation_does_not_open_evidence(self):
        original=audit.a.read
        def guarded(path):
            self.assertNotIn('evidence',Path(path).resolve().relative_to(self.root.resolve()).parts)
            return original(path)
        with patch.object(audit.a,'read',side_effect=guarded):
            self.assertEqual(audit.validate_catalogue(self.root),25)

    def test_zero_word_not_a_logical(self):
        dist=audit.a.read(self.root/self.entry['distance_record']['path'])
        dist['folded_witness']=dict(parent_support=[],x=[],z=[])
        self.rewrite(self.entry['distance_record'],dist)
        with self.assertRaisesRegex(ValueError,'Invalid parent lift'): audit.validate_case(self.root,self.entry)

    def test_no_machine_specific_paths_in_export(self):
        for path in audit.DEFAULT.rglob('*.json'):
            text=path.read_text()
            self.assertIsNone(re.search(r'"/[^"\s]*/',text),str(path))


if __name__=='__main__': unittest.main(verbosity=2)
