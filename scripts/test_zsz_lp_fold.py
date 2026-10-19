"""Tests for the two halved ZSZ-LP instances in the paper's appendix table."""
import copy
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

FOLDER = Path(__file__).resolve().parents[1] / 'codes/group_algebra/zsz_lp_fold'
spec = importlib.util.spec_from_file_location('zsz_lp_fold_verify', FOLDER / 'verify.py')
v = importlib.util.module_from_spec(spec)
spec.loader.exec_module(v)


class ZSZFoldTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.doc = json.loads((FOLDER / 'instances.json').read_text())

    def check(self, change, message):
        doc = copy.deepcopy(self.doc)
        change(doc)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'instances.json'
            path.write_text(json.dumps(doc))
            with self.assertRaisesRegex(ValueError, message):
                v.validate(path)

    def test_both_instances_verify(self):
        self.assertEqual(v.validate(FOLDER / 'instances.json'), 2)

    def test_table_parameters(self):
        got = {i['table_column']: (i['parent']['n'], i['parent']['k'], i['parent']['upper_bound'],
                                   i['fold']['n'], i['fold']['k'], i['fold']['upper_bound'])
               for i in self.doc['instances']}
        self.assertEqual(got, {'I': (320, 64, 12, 160, 32, 11), 'II': (550, 110, 18, 275, 55, 14)})

    def test_seed_must_be_derived_from_phi(self):
        self.check(lambda d: d['instances'][0]['b1'].__setitem__(1, [3, 7]), 'b1')

    def test_twist_in_image_of_mu_rejected(self):
        # z = e is always mu(e), so theta_z has fixed points.
        self.check(lambda d: d['instances'][0].update(twist=[0, 0]), 'twist')

    def test_admissible_twist_list_checked(self):
        self.check(lambda d: d['instances'][0].update(admissible_twists=[[2, 0]]), 'admissible')

    def test_wrong_fold_k_rejected(self):
        self.check(lambda d: d['instances'][1]['fold'].update(k=56), 'fold k')

    def test_y_count_checked(self):
        self.check(lambda d: d['instances'][1]['fold'].update(y_positions=11), 'Y positions')

    def test_girth_checked(self):
        self.check(lambda d: d['instances'][1]['parent'].update(girth=6), 'girth')

    def test_parent_logical_must_have_zero_syndrome(self):
        def change(d):
            support = d['instances'][0]['parent']['logical']['support']
            support[0] += 1
        self.check(change, 'parent logical')

    def test_fold_logical_weight_must_match_bound(self):
        self.check(lambda d: d['instances'][0]['fold'].update(upper_bound=10), 'fold logical')

    def test_fold_stabilizer_is_not_a_logical(self):
        def change(d):
            inst = d['instances'][0]
            x, z = v.folded_checks(v.build(inst))[0]
            inst['fold']['logical'] = dict(x=v.support(x), z=v.support(z))
            inst['fold']['upper_bound'] = v.popcount(x | z)
        self.check(change, 'fold logical')


if __name__ == '__main__':
    unittest.main()
