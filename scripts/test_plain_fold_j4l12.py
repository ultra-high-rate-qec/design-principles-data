"""Tests for the J4L12 plain-fold catalogue, validated without local evidence.

Lower bounds are checked against their audit summaries and are not reproved.
"""
import copy
import json
import re
from pathlib import Path
import shutil
import tempfile
import unittest

from catalogue_files import data_files
import validate_plain_fold_j4l12 as v


class J4L12Tests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalogue = v.a.read(v.DEFAULT/'catalogue.json')
        cls.rows = {e['task_id']:e for e in cls.catalogue['codes']}

    def fixture(self, ident='plain412_original_p31'):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        root = Path(tmp.name)/'j4l12'
        shutil.copytree(v.DEFAULT, root, ignore=shutil.ignore_patterns('evidence'))
        return root, copy.deepcopy(self.rows[ident])

    def rewrite(self, root, ref, value):
        path = root/ref['path']
        path.write_text(json.dumps(value))
        ref['sha256'] = v.a.sha(path)

    def test_clean_clone_without_evidence(self):
        root,_ = self.fixture()
        self.assertFalse((root/'evidence').exists())
        self.assertEqual(v.validate_catalogue(root),4)
        self.assertEqual(self.catalogue['exact_count'],1)
        self.assertEqual(self.catalogue['parent_exact_count'],3)

    def test_latest_small_distances(self):
        p31=self.rows['plain412_original_p31'];p41=self.rows[v.FLAGSHIP]
        self.assertEqual((p31['lower_bound'],p31['upper_bound'],p31['d']),(15,15,15))
        self.assertEqual((p41['lower_bound'],p41['upper_bound'],p41['d']),(15,18,None))

    def test_local_evidence_not_in_shared_checksums(self):
        root,_=self.fixture()
        (root/'evidence').mkdir()
        (root/'evidence/local-only.json').write_text('{"not_shared":true}')
        self.assertFalse(any('evidence' in p.relative_to(root).parts for p in data_files(root)))
        v.a.checksums(root)

    def test_only_catalogued_codes_have_files(self):
        stems={p.stem for d in ('parents','instances','distance') for p in (v.DEFAULT/d).iterdir()}
        self.assertEqual(stems,set(self.rows))

    def test_uncatalogued_code_file_rejected(self):
        root,_=self.fixture()
        extra=root/'instances/extra.json'
        shutil.copy(root/'instances/plain412_original_p31.json',extra)
        with (root/'SHA256SUMS').open('a') as fh:
            fh.write(v.a.sha(extra)+'  instances/extra.json\n')
        with self.assertRaisesRegex(ValueError,'Uncatalogued code file'):
            v.validate_catalogue(root)

    def test_false_folded_exactness_rejected(self):
        root,entry=self.fixture(v.FLAGSHIP)
        entry.update(d=15,distance_status='exact')
        with self.assertRaisesRegex(ValueError,'False folded exactness'):
            v.validate_case(root,entry)

    def test_zero_witness_rejected(self):
        root,entry=self.fixture()
        distance=v.a.read(root/entry['distance_record']['path'])
        distance['folded_witness']=dict(parent_support=[],x=[],z=[])
        self.rewrite(root,entry['distance_record'],distance)
        with self.assertRaisesRegex(ValueError,'Invalid parent logical'):
            v.validate_case(root,entry)

    def test_y_overlap_counts_once(self):
        distance=v.a.read(v.a.referenced(v.DEFAULT,self.rows['plain412_original_p31']['distance_record']))
        witness=distance['folded_witness']
        self.assertEqual(len(set(witness['x'])|set(witness['z'])),15)
        self.assertEqual(len(witness['x'])+len(witness['z']),20)

    def test_explicit_checks_reconstructed(self):
        root,entry=self.fixture()
        code=v.a.read(root/entry['definition']['path'])
        code['checks'][0]['x']=[]
        self.rewrite(root,entry['definition'],code)
        with self.assertRaisesRegex(ValueError,'Explicit checks'):
            v.validate_case(root,entry)

    def mutate_summary(self, change, message):
        root,entry=self.fixture()
        distance=v.a.read(root/entry['distance_record']['path'])
        change(distance['audit_summary'])
        self.rewrite(root,entry['distance_record'],distance)
        with self.assertRaisesRegex(ValueError,message):
            v.validate_case(root,entry)

    def test_only_summary_records_accepted(self):
        root,entry=self.fixture()
        distance=v.a.read(root/entry['distance_record']['path'])
        distance['schema']='plain-folded-pp-distance-record-v2'
        self.rewrite(root,entry['distance_record'],distance)
        with self.assertRaisesRegex(ValueError,'summary'):
            v.validate_case(root,entry)

    def test_wrong_physical_binding_rejected(self):
        self.mutate_summary(lambda s:s.update(fold_map_sha256='0'*64),'physical binding')

    def test_inconsistent_summary_bounds_rejected(self):
        self.mutate_summary(lambda s:s['reported_bounds'].update(folded=[16,16]),'bounds mismatch')

    def test_cannot_claim_local_distance_proof(self):
        self.mutate_summary(lambda s:s.update(full_evidence_included=True),'bundled proof')

    def test_malformed_external_digest_rejected(self):
        self.mutate_summary(lambda s:s['external_artifacts'][0].update(sha256='not-a-digest'),'audit identifier')

    def test_no_machine_paths_in_shared_json(self):
        for path in data_files(v.DEFAULT):
            if path.suffix=='.json':
                self.assertIsNone(re.search(r'"/[^"\s]*/',path.read_text()),str(path))


if __name__=='__main__':
    unittest.main(verbosity=2)
