"""Regression checks for the reversing-fold families in codes/reverse_fold."""
import hashlib
import json
from pathlib import Path
import shutil
import tempfile
import unittest

from catalogue_files import data_files
from fold_common import popcount, support
import validate_reverse_fold as v

FAMILY_COUNTS = {'j3l8': 17, 'j3l10': 13, 'j3l12': 13, 'j3l14': 8,
                 'j4l10': 32, 'j4l12': 15, 'j4l14': 8, 'j4l16': 7}


class ReverseFoldTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / 'reverse_fold'
        shutil.copytree(v.DEFAULT, self.root, ignore=shutil.ignore_patterns('evidence'))

    def catalogue(self, family):
        return json.loads((self.root / family / 'catalogue.json').read_text())

    def entry(self, family, ident):
        return next(e for e in self.catalogue(family)['codes'] if e['id'] == ident)

    def save(self, family, catalogue=None):
        """Write a family catalogue, then repin the family manifest and the index."""
        base = self.root / family
        if catalogue is not None:
            (base / 'catalogue.json').write_text(json.dumps(catalogue, indent=1) + '\n')
        lines = sorted(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(base)}\n"
                       for p in data_files(base))
        (base / 'SHA256SUMS').write_text(''.join(sorted(lines, key=lambda line: line.split('  ', 1)[1])))
        index = json.loads((self.root / 'catalogue.json').read_text())
        for item in index['families']:
            if item['id'] == family:
                item['catalogue']['sha256'] = hashlib.sha256((base / 'catalogue.json').read_bytes()).hexdigest()
        (self.root / 'catalogue.json').write_text(json.dumps(index, indent=1) + '\n')

    def rewrite_spec(self, family, ident, change):
        catalogue = self.catalogue(family)
        entry = next(e for e in catalogue['codes'] if e['id'] == ident)
        path = self.root / family / entry['definition']['path']
        record = json.loads(path.read_text())
        change(record)
        path.write_text(json.dumps(record, indent=1) + '\n')
        entry['definition']['sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
        self.save(family, catalogue)

    def rewrite_witnesses(self, family, change):
        path = self.root / family / 'witnesses.json'
        doc = json.loads(path.read_text())
        change(doc['witnesses'])
        path.write_text(json.dumps(doc, indent=1) + '\n')
        self.save(family)

    def test_one_directory_per_family(self):
        self.assertEqual(sorted(p.name for p in v.DEFAULT.iterdir() if p.is_dir()), sorted(v.FAMILIES))
        self.assertEqual(sorted(v.FAMILIES), sorted(FAMILY_COUNTS))

    def test_all_families_validate(self):
        self.assertEqual(v.validate_all(self.root), dict(families=8, folds=113, witnesses=90))

    def test_family_counts(self):
        index = json.loads((self.root / 'catalogue.json').read_text())
        self.assertEqual({f['id']: f['count'] for f in index['families']}, FAMILY_COUNTS)
        self.assertEqual(index['count'], sum(FAMILY_COUNTS.values()))

    def test_fold95_is_a_spec(self):
        e = self.entry('j4l10', 'reverse_j4l10_p19_k22')
        self.assertEqual((e['P'], e['n'], e['k'], e['distance']['status'], e['distance']['upper_bound']),
                         (19, 95, 22, 'exact', 11))

    def test_fold186_is_a_spec_of_the_plain_p31_parent(self):
        e = self.entry('j4l12', 'reverse_j4l12_p31_k65')
        self.assertEqual((e['n'], e['k'], e['distance']['status'], e['distance']['lower_bound']),
                         (186, 65, 'exact', 14))
        spec = json.loads((self.root / 'j4l12' / e['definition']['path']).read_text())['spec']
        tokens = (v.DEFAULT.parent / 'plain_fold/j4l12/parents/plain412_original_p31.cpm').read_text().split()
        values = list(map(int, tokens[6:]))
        P, E, rho, sigma, A, B = (spec[key] for key in ('P', 'E', 'rho', 'sigma', 'A', 'B'))
        D = [[(A[j] + B[c] - E[rho[j]][sigma[c]]) % P for c in range(12)] for j in range(4)]
        self.assertEqual(E, [values[i:i + 12] for i in range(0, 48, 12)])
        self.assertEqual(D, [values[i:i + 12] for i in range(48, 96, 12)])

    def test_certificate_code_hash_checked(self):
        self.rewrite_spec('j4l12', 'reverse_j4l12_p31_k65',
                          lambda r: r['lower_bound_summary'].update(code_sha256_16='0' * 16))
        with self.assertRaisesRegex(ValueError, 'code hash'):
            v.validate_family(self.root / 'j4l12')

    def test_lower_bound_summary_cutoff_checked(self):
        self.rewrite_spec('j4l10', 'reverse_j4l10_p19_k22',
                          lambda r: r['lower_bound_summary'].update(excluded_through_weight=9))
        with self.assertRaisesRegex(ValueError, 'excluded'):
            v.validate_family(self.root / 'j4l10')

    def test_definition_outside_family_rejected(self):
        catalogue = self.catalogue('j4l14')
        catalogue['codes'][0]['definition']['path'] = '../j4l16/' + self.catalogue('j4l16')['codes'][0]['definition']['path']
        self.save('j4l14', catalogue)
        with self.assertRaisesRegex(ValueError, 'outside'):
            v.validate_family(self.root / 'j4l14')

    def test_index_pins_each_family_catalogue(self):
        path = self.root / 'j3l8' / 'catalogue.json'
        path.write_text(path.read_text() + '\n')
        with self.assertRaisesRegex(ValueError, 'index'):
            v.validate_all(self.root)

    def test_wrong_k_rejected(self):
        self.rewrite_spec('j3l10', 'reverse_j3l10_p14_k30', lambda r: r.update(k=r['k'] + 1))
        with self.assertRaisesRegex(ValueError, 'k'):
            v.validate_family(self.root / 'j3l10')

    def test_catalogue_must_match_its_definition(self):
        catalogue = self.catalogue('j3l10')
        catalogue['codes'][0]['n'] += 2
        self.save('j3l10', catalogue)
        with self.assertRaisesRegex(ValueError, 'catalogue'):
            v.validate_family(self.root / 'j3l10')

    def test_broken_involution_rejected(self):
        def change(record):
            s = record['spec']['sigma']
            s[0], s[1] = s[1], s[0]
        self.rewrite_spec('j3l10', 'reverse_j3l10_p14_k30', change)
        with self.assertRaises(ValueError):
            v.validate_family(self.root / 'j3l10')

    def test_exact_needs_equal_bounds(self):
        catalogue = self.catalogue('j3l10')
        catalogue['codes'][0]['distance']['lower_bound'] -= 1
        self.save('j3l10', catalogue)
        self.rewrite_spec('j3l10', catalogue['codes'][0]['id'],
                          lambda r: r['distance'].update(lower_bound=r['distance']['lower_bound'] - 1))
        with self.assertRaisesRegex(ValueError, 'distance'):
            v.validate_family(self.root / 'j3l10')

    def test_stale_hash_rejected(self):
        e = self.entry('j3l12', 'reverse_j3l12_p16_k50')
        path = self.root / 'j3l12' / e['definition']['path']
        path.write_text(path.read_text().replace('"schema"', '"schema" ', 1))
        with self.assertRaises(ValueError):
            v.validate_family(self.root / 'j3l12')

    def test_witness_counts(self):
        counts = {f: v.validate_witnesses(self.root / f) for f in v.FAMILIES}
        self.assertEqual(sum(counts.values()), 90)
        self.assertEqual(counts['j4l10'], 9)
        self.assertEqual(counts['j4l12'], 15)

    def test_tampered_witness_rejected(self):
        def change(w):
            first = w[sorted(w)[0]]
            first['x'] = sorted(set(first['x']) ^ {0})
            first['weight'] = len(set(first['x']) | set(first['z']))
        self.rewrite_witnesses('j3l8', change)
        with self.assertRaisesRegex(ValueError, 'witness'):
            v.validate_witnesses(self.root / 'j3l8')

    def test_witness_weight_must_equal_upper_bound(self):
        catalogue = self.catalogue('j3l8')
        catalogue['codes'][0]['distance']['upper_bound'] += 1
        self.save('j3l8', catalogue)
        with self.assertRaisesRegex(ValueError, 'witness'):
            v.validate_witnesses(self.root / 'j3l8')

    def test_witness_for_unknown_code_rejected(self):
        self.rewrite_witnesses('j3l8', lambda w: w.update(not_a_code=dict(weight=1, x=[0], z=[])))
        with self.assertRaisesRegex(ValueError, 'witness'):
            v.validate_witnesses(self.root / 'j3l8')

    def test_stabilizer_is_not_a_witness(self):
        def change(w):
            ident = sorted(w)[0]
            spec = json.loads((self.root / 'j3l8' / 'specs' / f'{ident}.json').read_text())['spec']
            x, z = v.fold(spec)[1][0]
            w[ident] = dict(weight=popcount(x | z), x=support(x), z=support(z))
        self.rewrite_witnesses('j3l8', change)
        with self.assertRaisesRegex(ValueError, 'witness'):
            v.validate_witnesses(self.root / 'j3l8')

    def test_unlisted_file_rejected(self):
        (self.root / 'j4l16' / 'specs' / 'extra.json').write_text('{}')
        with self.assertRaisesRegex(ValueError, 'checksum'):
            v.validate_family(self.root / 'j4l16')

    def test_markdown_tables_link_every_fold(self):
        for family in v.FAMILIES:
            table = (self.root / family / 'CATALOGUE.md').read_text()
            for e in self.catalogue(family)['codes']:
                self.assertIn('(' + e['definition']['path'] + ')', table, e['id'])


if __name__ == '__main__':
    unittest.main()
