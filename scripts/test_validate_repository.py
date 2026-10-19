"""Tests for the repository inventory validator."""
import contextlib
import hashlib
import io
import json
import re
import shutil
import subprocess
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import validate_repository as validator


class PublicationValidationTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)

    def put(self, relative, text):
        path = self.root / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def test_all_manifests_detect_edits_and_missing_files(self):
        payload = self.put('codes/other/data.json', '{}')
        self.put('codes/other/SHA256SUMS', hashlib.sha256(b'{}').hexdigest() + '  data.json\n')
        self.assertEqual(validator.validate_sha256s(), 1)
        payload.write_text('[]')
        with self.assertRaisesRegex(ValueError, 'SHA-256 mismatch'):
            validator.validate_sha256s()
        payload.unlink()
        with self.assertRaises((ValueError, OSError)):
            validator.validate_sha256s()

    def test_local_junk_and_ignored_evidence_skipped(self):
        for relative in ['.git/junk.json', '.venv/junk.json', 'work/junk.json', 'generated/junk.json',
                         'codes/a/evidence/junk.json', 'codes/b/runs/junk.json', 'codes/c/snapshots/x/junk.json']:
            self.put(relative, 'invalid')
        self.put('codes/a/data.json', '{}')
        self.assertEqual(validator.validate_data_files(), (1, 0))
        self.put('codes/a/bad.json', 'invalid')
        with self.assertRaises(ValueError):
            validator.validate_data_files()

    def test_decoding_npz_cannot_escape_the_inputs_tree(self):
        """An npz path in catalog.csv that points outside the inputs tree is rejected."""
        outside = self.root / 'outside.npz'
        outside.write_bytes(b'PK\x05\x06' + b'\x00' * 18)
        digest = hashlib.sha256(outside.read_bytes()).hexdigest()
        base = 'decoding/code_capacity/inputs'
        self.put(f'{base}/cpm/code_444.txt', 'cpm\n')
        cpm_digest = hashlib.sha256(b'cpm\n').hexdigest()
        self.put(f'{base}/catalog.csv',
                 'N,npz,cpm_sha256,npz_sha256\n'
                 f'444,../../../outside.npz,{cpm_digest},{digest}\n')
        with self.assertRaisesRegex(ValueError, 'missing or unsafe file path'):
            validator.validate_decoding_inputs()


class SharedFileTests(unittest.TestCase):
    """No tracked file lies under a local evidence directory or exceeds 1 MiB."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        patcher = patch.object(validator, 'ROOT', self.root)
        patcher.start()
        self.addCleanup(patcher.stop)

    def track(self, *files):
        for relative, size in files:
            path = self.root / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b'0' * size)
        return patch.object(validator, 'tracked_files', return_value=[r for r, _ in files])

    def test_small_files_pass(self):
        with self.track(('codes/a.json', 10), ('data/b.csv', validator.MAX_FILE_BYTES)):
            self.assertEqual(validator.validate_shared_files(), 2)

    def test_tracked_evidence_rejected(self):
        with self.track(('codes/x/evidence/proof.json', 10)):
            with self.assertRaisesRegex(ValueError, 'evidence'):
                validator.validate_shared_files()

    def test_tracked_generated_output_rejected(self):
        with self.track(('generated/figure.pdf', 10)):
            with self.assertRaisesRegex(ValueError, 'generated'):
                validator.validate_shared_files()

    def test_oversized_file_rejected(self):
        with self.track(('data/big.json', validator.MAX_FILE_BYTES + 1)):
            with self.assertRaisesRegex(ValueError, '1 MiB'):
                validator.validate_shared_files()


class ChecksumCoverageTests(unittest.TestCase):
    """Every tracked data file is listed in a SHA256SUMS, and the expected counts are asserted."""

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        patcher = patch.object(validator, 'ROOT', self.root)
        patcher.start()
        self.addCleanup(patcher.stop)
        for name in ('a.json', 'b.csv'):
            (self.root / 'x').mkdir(exist_ok=True)
            (self.root / 'x' / name).write_text('{}')

    def manifest(self, *names):
        lines = [f"{hashlib.sha256((self.root / 'x' / n).read_bytes()).hexdigest()}  {n}" for n in names]
        (self.root / 'x/SHA256SUMS').write_text('\n'.join(lines) + '\n')
        return patch.object(validator, 'tracked_files', return_value=['x/SHA256SUMS', 'x/a.json', 'x/b.csv'])

    def test_full_coverage_passes(self):
        with self.manifest('a.json', 'b.csv'):
            self.assertEqual(validator.validate_sha256s(), 2)

    def test_unlisted_data_file_rejected(self):
        with self.manifest('a.json'):
            with self.assertRaisesRegex(ValueError, 'b.csv'):
                validator.validate_sha256s()

    def test_counts_are_asserted(self):
        self.assertEqual(validator.EXPECTED_COUNTS['construction witnesses'], 16)
        with self.assertRaisesRegex(ValueError, 'construction witnesses'):
            validator.check_count('construction witnesses', 0)

    def test_frontier_manifest_is_regenerated_and_compared(self):
        self.assertIn('cpm_pp_distance_frontier_manifest.json', validator.GENERATED_TABLES)


class SharedRepositoryTests(unittest.TestCase):
    def test_repository_passes(self):
        self.assertGreater(validator.validate_shared_files(), 0)


class GeneratedTableTests(unittest.TestCase):
    """The tracked frontier CSVs equal a byte-for-byte regeneration from the tracked sources."""

    def test_tracked_frontier_tables_match_a_fresh_regeneration(self):
        self.assertEqual(validator.validate_generated_tables(), 4)

    def test_an_edited_distance_is_caught(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        root = Path(temp.name)
        shutil.copytree(validator.ROOT / 'data', root / 'data')
        shutil.copytree(validator.ROOT / 'scripts', root / 'scripts',
                        ignore=shutil.ignore_patterns('__pycache__'))
        # validate_generated_tables reads the regeneration command from the Makefile.
        shutil.copy(validator.ROOT / 'Makefile', root / 'Makefile')
        shutil.copytree(validator.ROOT / 'decoding', root / 'decoding')
        shutil.copytree(validator.ROOT / 'codes/css', root / 'codes/css')
        edited = root / 'data/cpm_pp_frontier/cpm_pp_distance_frontier.csv'
        edited.write_text(edited.read_text().replace('320,70,20,4,10,32',
                                                     '320,70,24,4,10,32'))
        with patch.object(validator, 'ROOT', root):
            with self.assertRaisesRegex(ValueError, 'does not match a fresh regeneration'):
                validator.validate_generated_tables()


class TestDiscoveryTests(unittest.TestCase):
    """Every tracked test file lies under a directory that ``make test`` discovers."""

    # Directories exempt from the discovery check.
    def tracked_test_files(self):
        probe = subprocess.run(["git", "ls-files"], cwd=validator.ROOT,
                               capture_output=True, text=True)
        if probe.returncode != 0:
            self.skipTest("not a git work tree")
        return [p for p in probe.stdout.split()
                if p.rsplit("/", 1)[-1].startswith("test_") and p.endswith(".py")]

    def test_every_tracked_test_file_is_discovered_or_declared(self):
        makefile = (validator.ROOT / "Makefile").read_text()
        roots = re.findall(r"unittest discover -s (\S+)", makefile)
        self.assertTrue(roots, "the test target discovers no roots")
        stray = [path for path in self.tracked_test_files()
                 if not any(path.startswith(f"{root}/") for root in roots)]
        self.assertEqual(stray, [], f"tracked test files no root discovers: {stray}")


class N372InventoryTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.base = self.root / 'codes/css/binomial_n372'
        shutil.copytree(validator.ROOT / 'codes/css/binomial_n372', self.base)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)

    def test_full_inventory(self):
        self.assertEqual(validator.validate_n372_catalogue(), 2)

    def test_missing_instance_rejected(self):
        next((self.base / 'instances').glob('*.json')).unlink()
        with self.assertRaisesRegex(ValueError, 'missing'):
            validator.validate_n372_catalogue()

    def test_catalogue_metadata_mismatch_rejected(self):
        path = self.base / 'catalogue.csv'
        path.write_text(path.read_text().replace('372,128,18', '372,129,18'))
        with self.assertRaisesRegex(ValueError, 'catalogue/JSON mismatch'):
            validator.validate_n372_catalogue()

    def test_binomial_P_must_be_group_order(self):
        path = self.base / 'catalogue.csv'
        path.write_text(path.read_text().replace(',6,62,Z_2 x Z_31,', ',6,31,Z_2 x Z_31,'))
        with self.assertRaisesRegex(ValueError, 'catalogue/JSON mismatch'):
            validator.validate_n372_catalogue()

    def test_checksum_omission_rejected(self):
        path = self.base / 'SHA256SUMS'
        path.write_text('\n'.join(line for line in path.read_text().splitlines()
                                  if 'instances/' not in line) + '\n')
        with self.assertRaisesRegex(ValueError, 'omits essential'):
            validator.validate_n372_catalogue()


class N372DistanceTests(unittest.TestCase):
    """validate_instances.py checks the stored witnesses and the X<->Z swap."""
    SOURCE = Path(validator.__file__).resolve().parents[1] / 'codes/css/binomial_n372'

    def setUp(self):
        import importlib.util
        spec = importlib.util.spec_from_file_location('validate_instances', self.SOURCE / 'validate_instances.py')
        self.module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.module)
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.path = Path(self.temp.name) / 'instance.json'
        self.record = json.loads((self.SOURCE / 'instances/ppbinom_n372_k128_a.json').read_text())

    def check(self, record):
        self.path.write_text(json.dumps(record))
        with contextlib.redirect_stdout(io.StringIO()):
            return self.module.validate(self.path)

    def test_stored_witnesses_pass(self):
        self.assertTrue(self.check(self.record))

    def test_wrong_weight_rejected(self):
        self.record['distance']['x_logical_support'] = self.record['distance']['x_logical_support'][1:]
        self.assertFalse(self.check(self.record))

    def test_stabilizer_rejected_as_logical(self):
        moduli = [int(m) for m in self.record['group']]
        row = self.module.lift(self.record['e_terms'], moduli)[0]
        self.record['distance']['value'] = int(row.sum())
        self.record['distance']['x_logical_support'] = [int(i) for i in row.nonzero()[0]]
        self.assertFalse(self.check(self.record))

    def test_z_witness_outside_kernel_rejected(self):
        support = self.record['distance']['z_logical_support']
        spare = next(i for i in range(372) if i not in support)
        self.record['distance']['z_logical_support'] = sorted(support[1:] + [spare])
        self.assertFalse(self.check(self.record))

    def test_wrong_swap_rejected(self):
        sigma = self.record['distance']['xz_swap']['sigma']
        sigma[0], sigma[1] = sigma[1], sigma[0]
        self.assertFalse(self.check(self.record))

    def test_both_instances_pass(self):
        record = json.loads((self.SOURCE / 'instances/ppbinom_n372_k128_b.json').read_text())
        self.assertTrue(self.check(record))

    def test_lower_bound_must_reach_the_distance(self):
        self.record['distance']['lower_bound']['excluded_through_weight'] = 15
        self.assertFalse(self.check(self.record))

    def test_even_logicals_claim_must_follow_the_parity(self):
        bound = self.record['distance']['lower_bound']
        bound['excluded_through_weight'], bound['all_x_logicals_even'] = 16, True
        self.assertFalse(self.check(self.record))

    def test_girth_is_checked_exactly(self):
        self.record['girth'] = 8
        self.assertFalse(self.check(self.record))

    def test_terms_per_cell_checked(self):
        self.record['terms_per_cell'] = 3
        self.assertFalse(self.check(self.record))

    def test_d_terms_must_be_minus_e_through_sigma(self):
        self.record['sigma'] = self.record['sigma'][1:] + self.record['sigma'][:1]
        self.assertFalse(self.check(self.record))


class FamilyCheckWeightTests(unittest.TestCase):
    """code_families.csv gives each stored fold the Pauli weight of its heaviest check."""
    HEADER = 'family,name,n,k,d_lo,d_hi,d_bound,check_weight,source,arxiv,table,origin,note\n'

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)
        instance = self.root / 'codes/plain_fold/j3l10/instances/plain_x.json'
        instance.parent.mkdir(parents=True)
        instance.write_text(json.dumps({'max_check_weight': 9}))

    def write(self, weight):
        path = self.root / 'data/comparison/code_families.csv'
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.HEADER + f'Halved,fold_x,10,2,3,3,exact,{weight},this work,,,repo,'
                        'symplectic halving; plain-involution catalogue plain_x\n')

    def test_matching_weight_passes(self):
        self.write(9)
        self.assertEqual(validator.validate_family_check_weights(), 1)

    def test_parent_row_weight_rejected(self):
        self.write(10)
        with self.assertRaisesRegex(ValueError, 'check_weight'):
            validator.validate_family_check_weights()

    def test_missing_definition_rejected(self):
        self.write(9)
        (self.root / 'codes/plain_fold/j3l10/instances/plain_x.json').unlink()
        with self.assertRaisesRegex(ValueError, 'plain_x'):
            validator.validate_family_check_weights()


class ExactIntervalWitnessTests(unittest.TestCase):
    """Each exact interval record has a CPM definition in codes/css/cpm_pp and a witness that is a logical of it."""
    SOURCE = Path(validator.__file__).resolve().parents[1]
    INTERVALS = 'codes/css/cpm_pp/distance/intervals'

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        for relative in (f'{self.INTERVALS}/intervals.json',
                         f'{self.INTERVALS}/exact_witnesses/qc_876_298_x_w22.json',
                         'codes/css/cpm_pp/instances/qc_876_298_22.cpm'):
            (self.root / relative).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(self.SOURCE / relative, self.root / relative)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)
        self.witness = self.root / self.INTERVALS / 'exact_witnesses/qc_876_298_x_w22.json'

    def test_exact_record_witness_passes(self):
        self.assertEqual(validator.validate_exact_interval_witnesses(), 1)

    def test_missing_definition_rejected(self):
        (self.root / 'codes/css/cpm_pp/instances/qc_876_298_22.cpm').unlink()
        with self.assertRaisesRegex(ValueError, 'definition'):
            validator.validate_exact_interval_witnesses()

    def test_non_logical_witness_rejected(self):
        record = json.loads(self.witness.read_text())
        support = record['witness']['support']
        record['witness']['support'] = support[:-1] + [next(q for q in range(876) if q not in support)]
        self.witness.write_text(json.dumps(record))
        with self.assertRaisesRegex(ValueError, 'witness'):
            validator.validate_exact_interval_witnesses()


class SupplementEvidenceTests(unittest.TestCase):
    """Each exact supplement record that names evidence under codes/ agrees with it."""
    SUPPLEMENT = Path(validator.__file__).resolve().parents[1] / 'data/cpm_pp_frontier/exact_supplement.json'

    def edited(self, mutate):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        data = json.loads(self.SUPPLEMENT.read_text())
        mutate(data['records'])
        path = Path(temp.name) / 'exact_supplement.json'
        path.write_text(json.dumps(data))
        return path

    def test_linked_records_pass(self):
        self.assertEqual(validator.validate_supplement_evidence(), 14)

    def test_only_two_records_lack_evidence(self):
        records = json.loads(self.SUPPLEMENT.read_text())['records']
        self.assertEqual({r['instance'] for r in records if r['evidence'] is None},
                         {'subgroup_pp_J4_L10_P11', 'j4l10_p37_ref_candidate_0001_d22'})

    def test_distance_disagreeing_with_evidence_rejected(self):
        def mutate(records):
            next(r for r in records if r['instance'] == 'reverse_j4l10_p32')['distance'] = 22
        with self.assertRaisesRegex(ValueError, 'evidence'):
            validator.validate_supplement_evidence(self.edited(mutate))

    def test_missing_evidence_file_rejected(self):
        def mutate(records):
            next(r for r in records if r['instance'] == 'qc_372_130_18')['evidence'] = 'codes/css/cpm_pp/distance/none.json'
        with self.assertRaisesRegex(ValueError, 'evidence'):
            validator.validate_supplement_evidence(self.edited(mutate))

    def test_layout(self):
        root = validator.ROOT
        self.assertFalse((root / 'data/distance').exists())
        self.assertFalse((root / 'data/density_evolution').exists())
        for relative in ('data/cpm_pp_frontier/exact_supplement.json', 'codes/css/cpm_pp/distance/intervals/intervals.json',
                         'decoding/density_evolution/p50.tsv', 'decoding/density_evolution/de_codes.json'):
            self.assertTrue((root / relative).is_file(), relative)


class SupplementLogicalTests(unittest.TestCase):
    """Stored logicals in a supplement record are checked against the .cpm definition with the matching hash."""
    SOURCE = Path(validator.__file__).resolve().parents[1]
    RECORDS = 'codes/css/cpm_pp/distance/qc_372_130_18.json'

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        for relative in (self.RECORDS, 'codes/css/cpm_pp/instances/qc_372_130_18.cpm'):
            (self.root / relative).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(self.SOURCE / relative, self.root / relative)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)
        self.path = self.root / self.RECORDS
        self.payload = json.loads(self.path.read_text())
        self.record = self.payload['records'][0]

    def save(self):
        self.path.write_text(json.dumps(self.payload))

    def test_stored_logicals_and_swap_pass(self):
        self.assertEqual(validator.validate_supplement_logicals(), 1)

    def test_missing_definition_rejected(self):
        (self.root / 'codes/css/cpm_pp/instances/qc_372_130_18.cpm').unlink()
        with self.assertRaisesRegex(ValueError, 'definition'):
            validator.validate_supplement_logicals()

    def test_wrong_parameters_rejected(self):
        self.record['k'] = 128
        self.save()
        with self.assertRaisesRegex(ValueError, 'parameters'):
            validator.validate_supplement_logicals()

    def test_short_logical_rejected(self):
        self.record['x_logical_support'] = self.record['x_logical_support'][1:]
        self.save()
        with self.assertRaisesRegex(ValueError, 'X logical'):
            validator.validate_supplement_logicals()

    def test_non_logical_rejected(self):
        support = self.record['z_logical_support']
        self.record['z_logical_support'] = support[:-1] + [next(q for q in range(372) if q not in support)]
        self.save()
        with self.assertRaisesRegex(ValueError, 'Z logical'):
            validator.validate_supplement_logicals()

    def test_wrong_swap_rejected(self):
        sigma = self.record['xz_swap']['sigma']
        sigma[0], sigma[1] = sigma[1], sigma[0]
        self.save()
        with self.assertRaisesRegex(ValueError, 'swap'):
            validator.validate_supplement_logicals()


class FamilyBoundTests(unittest.TestCase):
    """d_bound agrees with the d_lo..d_hi bracket in code_families.csv."""
    HEADER = 'family,name,n,k,d_lo,d_hi,d_bound,check_weight,source,arxiv,table,origin,note\n'

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)

    def check(self, lo, hi, bound):
        path = self.root / 'data/comparison/code_families.csv'
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(self.HEADER + f'LP,code_x,100,4,{lo},{hi},{bound},6,,,,,\n')
        return validator.validate_family_bounds()

    def test_repository_table_is_consistent(self):
        with patch.object(validator, 'ROOT', Path(validator.__file__).resolve().parents[1]):
            self.assertGreater(validator.validate_family_bounds(), 400)

    def test_consistent_rows_pass(self):
        self.assertEqual(self.check(12, 12, 'exact'), 1)
        self.assertEqual(self.check(10, 14, 'range'), 1)
        self.assertEqual(self.check('', 14, 'upper'), 1)

    def test_range_without_a_gap_rejected(self):
        with self.assertRaisesRegex(ValueError, 'code_x'):
            self.check(16, 16, 'range')

    def test_exact_bracket_mismatch_rejected(self):
        with self.assertRaisesRegex(ValueError, 'code_x'):
            self.check(14, 16, 'exact')

    def test_unknown_bound_rejected(self):
        with self.assertRaisesRegex(ValueError, 'code_x'):
            self.check(16, 16, 'operational')


class PermanentVectorTests(unittest.TestCase):
    """Each interval record has its definition, and both permanent vectors are logicals."""
    SOURCE = Path(validator.__file__).resolve().parents[1]
    INTERVALS = 'codes/css/cpm_pp/distance/intervals'

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        shutil.copytree(self.SOURCE / self.INTERVALS, self.root / self.INTERVALS)
        for relative in ('codes/css/cpm_pp/instances/qc_876_298_22.cpm',
                         'decoding/code_capacity/inputs/cpm/qc_1068_362.cpm'):
            (self.root / relative).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(self.SOURCE / relative, self.root / relative)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)

    def edit(self, relative, mutate):
        path = self.root / self.INTERVALS / relative
        data = json.loads(path.read_text())
        mutate(data)
        path.write_text(json.dumps(data))

    def test_all_records_pass(self):
        self.assertEqual(validator.validate_permanent_vectors(), 3)

    def test_missing_definition_rejected(self):
        (self.root / self.INTERVALS / 'qc_948_322.cpm').unlink()
        with self.assertRaisesRegex(ValueError, 'j4_l12_p79_m2_l28'):
            validator.validate_permanent_vectors()

    def test_tampered_vector_rejected(self):
        def mutate(data):
            best = data['X']['best']
            block = next(iter(best['polynomial_supports']))
            positions = best['polynomial_supports'][block]
            positions[0] = next(t for t in range(data['P']) if t not in positions)
            best['support'] = sorted(t * data['L'] + int(b) for b, ts in best['polynomial_supports'].items() for t in ts)
        self.edit('permanent/qc_1068_362.json', mutate)
        with self.assertRaisesRegex(ValueError, 'j4_l12_p89_m0_l6'):
            validator.validate_permanent_vectors()

    def test_upper_endpoint_mismatch_rejected(self):
        def mutate(data):
            next(r for r in data['records'] if r['n'] == 948)['distance_upper'] = 78
        self.edit('intervals.json', mutate)
        with self.assertRaisesRegex(ValueError, 'j4_l12_p79_m2_l28'):
            validator.validate_permanent_vectors()


class ConstructionWitnessTests(unittest.TestCase):
    """Each construction witness is a logical of its folder's code, and supplement records reference it by hash."""
    SOURCE = Path(validator.__file__).resolve().parents[1]

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        shutil.copytree(self.SOURCE / 'codes/css/cpm_pp/distance/constructions',
                        self.root / 'codes/css/cpm_pp/distance/constructions')
        (self.root / 'data/cpm_pp_frontier').mkdir(parents=True)
        shutil.copy(self.SOURCE / 'data/cpm_pp_frontier/exact_supplement.json',
                    self.root / 'data/cpm_pp_frontier/exact_supplement.json')
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)

    def test_all_witnesses_pass(self):
        self.assertEqual(validator.validate_construction_witnesses(), 16)

    def test_tampered_witness_rejected(self):
        path = self.root / 'codes/css/cpm_pp/distance/constructions/j3_l8_p13_sample2944/X_through8.json'
        data = json.loads(path.read_text())
        support = data['witness']['support']
        support[0] = next(q for q in range(data['n']) if q not in support)
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'X_through8'):
            validator.validate_construction_witnesses()

    def test_supplement_hash_mismatch_rejected(self):
        path = self.root / 'data/cpm_pp_frontier/exact_supplement.json'
        data = json.loads(path.read_text())
        next(r for r in data['records'] if r['instance'] == 'j3_l8_p13_sample2944')['witness_X_sha256'] = '0' * 64
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'j3_l8_p13_sample2944'):
            validator.validate_construction_witnesses()


class CpmCatalogueTests(unittest.TestCase):
    """Catalogue parameters are recomputed from the .cpm files by the README rules."""
    SOURCE = Path(validator.__file__).resolve().parents[1] / 'codes/css/cpm_pp'
    HEADER = 'n,k,paper_distance,J,L,P,girth,primary,destination\n'
    ROWS = {'qc_472_122_14.cpm': '472,122,14,3,8,59,6,true,',
            'qc_472_122_16_g8.cpm': '472,122,16,3,8,59,8,true,'}

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.patch = patch.object(validator, 'ROOT', self.root)
        self.patch.start()
        self.addCleanup(self.patch.stop)
        self.addCleanup(self.temp.cleanup)
        (self.root / 'codes/css/cpm_pp/instances').mkdir(parents=True)
        for name in self.ROWS:
            shutil.copy(self.SOURCE / 'instances' / name, self.root / 'codes/css/cpm_pp/instances' / name)
        self.write(self.ROWS)

    def write(self, rows):
        text = self.HEADER + ''.join(row + 'instances/' + name + '\n' for name, row in rows.items())
        (self.root / 'codes/css/cpm_pp/paper_catalogue.csv').write_text(text)

    def change(self, name, column, value):
        fields = self.HEADER.strip().split(',')
        row = self.ROWS[name].split(',')
        row[fields.index(column)] = value
        self.write({**self.ROWS, name: ','.join(row)})

    def test_rebuilt_parameters_match(self):
        self.assertEqual(validator.validate_cpm_catalogue(), 2)

    def test_wrong_dimension_rejected(self):
        self.change('qc_472_122_14.cpm', 'k', '124')
        with self.assertRaisesRegex(ValueError, 'k '):
            validator.validate_cpm_catalogue()

    def test_wrong_length_rejected(self):
        self.change('qc_472_122_14.cpm', 'n', '480')
        with self.assertRaisesRegex(ValueError, 'n '):
            validator.validate_cpm_catalogue()

    def test_wrong_girth_rejected(self):
        self.change('qc_472_122_16_g8.cpm', 'girth', '6')
        with self.assertRaisesRegex(ValueError, 'girth'):
            validator.validate_cpm_catalogue()
        self.change('qc_472_122_14.cpm', 'girth', '8')
        with self.assertRaisesRegex(ValueError, 'girth'):
            validator.validate_cpm_catalogue()

    def test_opposite_z_shift_does_not_commute(self):
        path = self.root / 'codes/css/cpm_pp/instances/qc_472_122_14.cpm'
        lines = path.read_text().splitlines()
        P, J = 59, 3
        lines[2 + J:2 + 2 * J] = [' '.join(str(-int(x) % P) for x in line.split()) for line in lines[2 + J:2 + 2 * J]]
        path.write_text('\n'.join(lines) + '\n')
        with self.assertRaisesRegex(ValueError, 'commute'):
            validator.validate_cpm_catalogue()

    def test_row_count_must_match_header(self):
        path = self.root / 'codes/css/cpm_pp/instances/qc_472_122_14.cpm'
        path.write_text('\n'.join(path.read_text().splitlines()[:-1]) + '\n')
        with self.assertRaisesRegex(ValueError, 'rows'):
            validator.validate_cpm_catalogue()


if __name__ == '__main__':
    unittest.main()
