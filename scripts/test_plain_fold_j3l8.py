#!/usr/bin/env python3
"""Mutation tests for data integrity and physical/evidence validation."""
import copy
import json
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch

import validate_plain_fold_j3l8 as audit


class PlainCatalogueTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalogue = audit.read(audit.DEFAULT / "catalogue.json")

    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name) / "catalogue"
        shutil.copytree(audit.DEFAULT, self.root)
        self.entry = copy.deepcopy(next(r for r in self.catalogue["codes"] if r["P"] == 31))

    def rewrite(self, reference, value):
        path = self.root / reference["path"]
        path.write_text(json.dumps(value))
        reference["sha256"] = audit.sha(path)

    def change_distance(self, change):
        distance = audit.read(self.root / self.entry["distance_record"]["path"])
        change(distance)
        self.rewrite(self.entry["distance_record"], distance)

    def change_distance_child(self, key, change):
        self.change_distance(lambda distance: change(distance[key]["summary"]))

    def test_all_sixteen_cases(self):
        self.assertEqual(audit.validate_catalogue(), 16)

    def test_no_pending_cases_remain(self):
        self.assertEqual(self.catalogue["excluded_pending"], [])
        self.assertEqual({r["P"] for r in self.catalogue["codes"]},
                         {13, 31, 37, 41, 47, 53, 59, 67, 73, 79, 83, 89, 97, 103, 109, 113})

    def select_prefix(self, p=97):
        self.entry = copy.deepcopy(next(r for r in self.catalogue["codes"] if r["P"] == p))

    def change_prefix_bundle(self, change):
        self.select_prefix()
        self.change_distance_child("folded_exclusion", change)

    def change_shards(self, change):
        self.change_prefix_bundle(lambda b: change(b["shards_summary"]))

    def test_three_prefix_partitions_close_distance_eighteen(self):
        for p, n, k in ((97, 388, 99), (109, 436, 111), (113, 452, 115)):
            self.select_prefix(p)
            code = audit.validate_case(self.root, self.entry)
            distance = audit.read(self.root / self.entry["distance_record"]["path"])
            bundle = distance["folded_exclusion"]["summary"]
            self.assertEqual((code["n"], code["k"], code["exact_distance"]), (n, k, 18))
            self.assertEqual(distance["evidence_variant"], "prefix_partition_v1")
            self.assertEqual(bundle["schema"], "plain-folded-prefix-exclusion-bundle-v1")
            self.assertEqual(bundle["required_shards"], 270)
            self.assertEqual(bundle["shards_summary"]["count"], 270)
            self.assertNotIn("root_action_start", bundle)

    def test_missing_prefix_shard_rejected(self):
        self.change_shards(lambda summary: summary.update(count=269))
        with self.assertRaisesRegex(ValueError, "Missing, duplicate, or mismatched prefix shard"):
            audit.validate_case(self.root, self.entry)

    def test_shards_for_another_partition_rejected(self):
        self.change_shards(lambda summary: summary.update(shard_ids_sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "mismatched prefix shard"):
            audit.validate_case(self.root, self.entry)

    def test_shards_for_another_family_member_rejected(self):
        self.change_shards(lambda summary: summary.update(first_index=270))
        with self.assertRaisesRegex(ValueError, "mismatched prefix shard"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_timeout_receipt_is_not_exclusion(self):
        self.change_shards(lambda summary: summary.update(all_receipts_finished=False))
        with self.assertRaisesRegex(ValueError, "Nonterminal prefix receipt"):
            audit.validate_case(self.root, self.entry)

    def test_interrupted_prefix_result_is_not_exclusion(self):
        self.change_shards(lambda summary: summary.update(all_results_exclude=False))
        with self.assertRaisesRegex(ValueError, "Incomplete prefix result"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_over_budget_rejected(self):
        self.change_shards(lambda summary: summary.update(max_solver_seconds=1201))
        with self.assertRaisesRegex(ValueError, "Prefix solver budget"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_parent_floor_must_match_parent_proof(self):
        self.change_prefix_bundle(lambda b: b["coverage"][0]["result"]["summary"].update(parent_distance=22))
        with self.assertRaisesRegex(ValueError, "parameters/parent floor mismatch"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_parent_proof_must_bracket_its_witness(self):
        self.select_prefix()
        self.change_distance_child("parent_exclusion", lambda r: r.update(effective_max_weight=15))
        with self.assertRaisesRegex(ValueError, "Parent distance not bracketed"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_partition_replay_must_succeed(self):
        self.change_prefix_bundle(lambda b: b["partition_replay"].update(verified=False))
        with self.assertRaisesRegex(ValueError, "partition replay is missing, failed, or mismatched"):
            audit.validate_case(self.root, self.entry)

    def test_prefix_partition_replay_must_match_binary(self):
        self.change_prefix_bundle(lambda b: b["partition_replay"].update(binary_sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "partition replay is missing, failed, or mismatched"):
            audit.validate_case(self.root, self.entry)

    def test_missing_frontier_leaf_rejected_with_refreshed_hashes(self):
        def edit(bundle):
            row = bundle["coverage"][0]
            result = row["result"]["summary"]
            result["prefixes"].pop()
            row["prefix_count"] = len(result["prefixes"])
            row["partition_fingerprint"] = audit.prefix_fingerprint(dict(prefixes=result["prefixes"], early_terminals=[]))
        self.change_prefix_bundle(edit)
        with self.assertRaisesRegex(ValueError, "Missing prefix partition leaves"):
            audit.validate_case(self.root, self.entry)

    def select_p13(self):
        self.entry = copy.deepcopy(next(r for r in self.catalogue["codes"] if r["P"] == 13))

    def change_canary_result(self, key, change):
        self.select_p13()
        self.change_distance_child(key, change)

    def test_p13_exact_without_parent_distance_pruning(self):
        self.select_p13()
        code = audit.validate_case(self.root, self.entry)
        distance = audit.read(self.root / self.entry["distance_record"]["path"])
        lower = distance["folded_exclusion"]["summary"]
        self.assertEqual((code["n"], code["k"], code["exact_distance"], code["parent"]["exact_distance"]), (52, 15, 7, 8))
        self.assertEqual(lower["parent_distance"], 1)
        self.assertEqual(lower["max_symbol_weight"], 6)
        self.assertNotIn("parent_exclusion", distance)
        self.assertEqual({r["task_id"] for r in self.catalogue["supplementary_sources"]}, {self.entry["task_id"]})

    def test_p13_circular_parent_floor_rejected(self):
        self.change_canary_result("folded_exclusion", lambda r: r.update(parent_distance=8))
        with self.assertRaisesRegex(ValueError, "Circular parent floor"):
            audit.validate_case(self.root, self.entry)

    def test_p13_incomplete_roots_rejected(self):
        self.change_canary_result("folded_exclusion", lambda r: r.update(completed_root_actions=list(range(11)), completed_root_count=11))
        with self.assertRaisesRegex(ValueError, "Incomplete canary root coverage"):
            audit.validate_case(self.root, self.entry)

    def test_p13_shell_corruption_rejected(self):
        self.change_canary_result("folded_shell", lambda r: r["all_witness_actions"][0].update(actions=[0]))
        with self.assertRaisesRegex(ValueError, "Invalid canary action support"):
            audit.validate_case(self.root, self.entry)

    def select_p103(self):
        self.entry = copy.deepcopy(next(r for r in self.catalogue["codes"] if r["P"] == 103))

    def test_p103_new_witness_closes_old_exclusion(self):
        self.select_p103()
        distance = audit.read(self.root / self.entry["distance_record"]["path"])
        raw = distance["heuristic_witness_record"]["summary"]
        exclusion = distance["folded_exclusion"]["summary"]
        self.assertEqual((raw["witness"]["parent_weight"], raw["witness"]["actual_y"], raw["witness"]["actual_symbol_weight"]), (20, 3, 17))
        self.assertEqual(exclusion["max_symbol_weight"], 16)
        self.assertTrue(raw["no_lower_bound_claim"])
        audit.validate_case(self.root, self.entry)

    def test_heuristic_weight_corruption_rejected(self):
        self.select_p103()
        self.change_distance_child("heuristic_witness_record", lambda r: r["witness"].update(actual_symbol_weight=16))
        with self.assertRaisesRegex(ValueError, "Heuristic witness weight mismatch"):
            audit.validate_case(self.root, self.entry)

    def test_heuristic_input_identity_mismatch_rejected(self):
        self.select_p103()
        self.change_distance_child("provenance", lambda r: r["heuristic_witness_input"].update(sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "Heuristic provenance hash mismatch"):
            audit.validate_case(self.root, self.entry)

    def test_corrupt_plain_involution_rejected(self):
        code = audit.read(self.root / self.entry["definition"]["path"])
        code["plain_involution"]["B"][0] = (code["plain_involution"]["B"][0] + 1) % code["P"]
        self.rewrite(self.entry["definition"], code)
        with self.assertRaises(ValueError):
            audit.validate_case(self.root, self.entry)

    def test_explicit_check_corruption_rejected(self):
        code = audit.read(self.root / self.entry["definition"]["path"])
        code["checks"][0]["x"] = []
        self.rewrite(self.entry["definition"], code)
        with self.assertRaisesRegex(ValueError, "checks do not reconstruct"):
            audit.validate_case(self.root, self.entry)

    def test_incomplete_folded_roots_rejected_even_with_updated_hashes(self):
        self.change_distance_child("folded_exclusion", lambda r: r.update(completed_root_actions=[0, 1, 2, 3, 4], completed_root_count=5))
        with self.assertRaisesRegex(ValueError, "Incomplete folded root"):
            audit.validate_case(self.root, self.entry)

    def test_incomplete_parent_roots_rejected(self):
        self.change_distance_child("parent_exclusion", lambda r: r.update(completed_roots=[0, 1]))
        with self.assertRaisesRegex(ValueError, "Incomplete parent root"):
            audit.validate_case(self.root, self.entry)

    def test_stabilizer_is_not_a_logical_witness(self):
        distance = audit.read(self.root / self.entry["distance_record"]["path"])
        code = audit.read(self.root / self.entry["definition"]["path"])
        hx = audit.load_parent(self.root / self.entry["parent_cpm"]["path"])[5]
        distance["folded_witness"] = dict(parent_support=audit.support(hx[0]), x=code["checks"][0]["x"], z=code["checks"][0]["z"])
        self.rewrite(self.entry["distance_record"], distance)
        with self.assertRaisesRegex(ValueError, "witness is a stabilizer"):
            audit.validate_case(self.root, self.entry)

    def test_provenance_input_mismatch_rejected(self):
        self.change_distance_child("provenance", lambda r: r.update(input_parent_sha256="0" * 64))
        with self.assertRaisesRegex(ValueError, "provenance mismatch"):
            audit.validate_case(self.root, self.entry)

    def test_evidence_reference_must_be_external_digest_and_summary(self):
        for key, change in (("parent_exclusion", dict(path="distance/x.json")),
                            ("provenance", dict(sha256="0" * 63)), ("folded_exclusion", dict(summary=None))):
            self.setUp()
            self.change_distance(lambda d: d[key].update(change))
            with self.assertRaisesRegex(ValueError, "external evidence"):
                audit.validate_case(self.root, self.entry)

    def test_validation_does_not_open_evidence(self):
        original = audit.read
        def guarded(path):
            self.assertNotIn("evidence", Path(path).resolve().relative_to(self.root.resolve()).parts)
            return original(path)
        with patch.object(audit, "read", side_effect=guarded):
            self.assertEqual(audit.validate_catalogue(self.root), 16)

    def test_y_counts_once(self):
        distance = audit.read(self.root / self.entry["distance_record"]["path"])
        x, z = map(set, (distance["folded_witness"]["x"], distance["folded_witness"]["z"]))
        self.assertTrue(x & z)
        self.assertEqual(len(x | z), self.entry["d"])
        self.assertGreater(len(x) + len(z), self.entry["d"])

    def test_checksum_corruption_rejected(self):
        path = self.root / self.entry["definition"]["path"]
        path.write_text(path.read_text() + "\n")
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            audit.validate_catalogue(self.root)


if __name__ == "__main__":
    unittest.main()
