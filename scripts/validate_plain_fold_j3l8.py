#!/usr/bin/env python3
"""Validate the J3L8 plain-fold definitions, witnesses and exclusion-record summaries.

Search outputs are kept outside the repository. Each distance record names
them by SHA-256 and carries a summary of each, and the summaries are checked.
Minimum distances are not recomputed. Requires only the Python standard library.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from fold_common import (action, basis, checksums, external, fold, independent_indices, member, orbit_roots,
                         permute, popcount, read, referenced, require, sha, support, vector)

DEFAULT = Path(__file__).resolve().parents[1] / "codes/plain_fold/j3l8"


def load_parent(path):
    tokens = path.read_text().split()
    require(len(tokens) >= 6 and tokens[0] == "CPM_CSS_V1", "Invalid parent CPM")
    p, ell, jx, jz = map(int, tokens[2:6])
    require(p > 0 and (ell, jx, jz) == (8, 3, 3) and p % 2, "Unsupported catalogue family")
    values = list(map(int, tokens[6:]))
    require(len(values) == ell * (jx + jz) and all(0 <= v < p for v in values), "Invalid CPM exponents")
    arrays = [values[i:i + ell] for i in range(0, len(values), ell)]
    def lift(rows):
        return [sum(1 << (((t - e) % p) * ell + l) for l, e in enumerate(row)) for row in rows for t in range(p)]
    return tokens[1], p, ell, arrays[:jx], arrays[jx:], lift(arrays[:jx]), lift(arrays[jx:])


def validate_p13_evidence(root, entry, code, distance, hx, hz, reps, pi, tau):
    """Check the P13 folded exclusion, shell witnesses and certificate, then derive the parent floor."""
    n = code["n"]
    require((code["task_id"], code["P"], n, code["k"]) == ("j3l8_p13_00382", 13, 52, 15), "Wrong P13 canary instance")
    require(distance["schema"] == "plain-folded-pp-distance-record-v1" and distance["parent_cpm_sha256"] == code["parent"]["cpm_sha256"], "Canary distance identity mismatch")
    require(distance["parent_distance_derivation"] == "independent_folded_floor_and_even_parent_kernel", "Wrong canary parent derivation")
    require("parent_exclusion" not in distance, "Ambiguous canary parent proof")
    lower = external(distance["folded_exclusion"])
    upper = external(distance["folded_shell"])
    certificate = external(distance["canary_certificate"])
    proof = external(distance["provenance"])
    require(proof["generation"] == "p13_canary" and proof["import_validation"] == "passed", "Missing canary import validation")
    require(proof["input_parent_sha256"] == distance["parent_cpm_sha256"] and proof["result_sha256"] == distance["folded_exclusion"]["sha256"], "Canary provenance mismatch")
    require(certificate["schema"] == "p13-plain-fold-symmetry-canary-certificate-v1" and certificate["certificate_status"] == "valid_exact_canary", "Unvalidated canary certificate")
    require(certificate["provenance"]["input"]["sha256"] == distance["parent_cpm_sha256"] and certificate["provenance"]["solver_source"]["sha256"] == proof["solver_source_sha256"], "Canary input/source mismatch")
    original_pi = certificate["symmetry"]["plain_involution"]
    sigma, offsets = original_pi["sigma"], original_pi["offset"]
    require(code["plain_involution"] == dict(sigma=sigma, B=[offsets[sigma[l]] for l in range(8)]), "Canary folding map mismatch")
    for field in ("folded_exclusion", "folded_shell", "canary_certificate"):
        source = proof["sources"][field]
        require(source["archived_sha256"] == distance[field]["sha256"], "Canary normalized evidence hash mismatch")
        digest = source["sha256"]
        require(len(digest) == 64 and set(digest) <= set("0123456789abcdef"), "Invalid canary source hash")
        expected_transform = "omit_solver_build_and_run_commands" if field == "canary_certificate" else "omit_provenance"
        require(source["normalization"] == expected_transform, "Undocumented canary normalization")
    action_tau = action(tau, reps, pi)
    roots = list(range(12))
    require(orbit_roots([action_tau]) == roots, "Canary translation root coverage mismatch")
    require(certificate["symmetry"]["translation"]["action_permutation"] == action_tau and certificate["symmetry"]["translation"]["root_action_transversal"] == roots, "Canary recorded symmetry mismatch")
    for record, cutoff, field, label in ((lower, 6, "folded_exclusion", "w6_no_parent_floor"), (upper, 7, "folded_shell", "w7_no_parent_floor")):
        require(record["schema"] == "folded-p13-symbol-frontier-distance-v2" and record["search_mode"] == "frontier", "Wrong canary search mode")
        require((record["parent_n"], record["folded_n"], record["folded_k"], record["max_symbol_weight"]) == (104, 52, 15, cutoff), "Wrong canary cutoff/parameters")
        require(record["parent_distance"] == 1, "Circular parent floor in independent canary proof")
        require(record["target_y"] == record["target_single"] == record["target_parent_hamming_weight"] == -1, "Restricted canary shell")
        require(record["root_action_start"] == 0 and record["root_action_end"] == 12 and record["completed_root_count"] == 12 and record["completed_root_actions"] == roots, "Incomplete canary root coverage")
        require(record["complete"] is True and record["enumeration_complete"] is True and record["full_root_coverage"] is True and record["stop_on_witness"] is False, "Incomplete canary enumeration")
        receipt = certificate["runs"][label]
        require(receipt["sha256"] == proof["sources"][field]["sha256"] and receipt["completed_root_actions"] == roots and receipt["raw_interval_complete"] is True, "Canary original receipt mismatch")
    require(lower["found"] is False and lower["exclusion_complete"] is True and lower["witness"] is None and lower["all_witness_actions"] == [], "Nonterminal canary exclusion")
    require(upper["found"] is True and upper["exclusion_complete"] is False, "Missing canary upper witness")
    require(certificate["claim"]["exact_distance"] == 7 and certificate["claim"]["global_exclusion_complete_through_symbol_weight"] == 6, "Canary claim mismatch")

    bx, bz = basis(hx), basis(hz)
    require(member((1 << (2 * n)) - 1, bz), "Canary parent kernel is not certified even")
    parent_floor = lower["max_symbol_weight"] + 1
    parent_floor += parent_floor % 2
    parent_word = vector(distance["parent_witness_support"], 2 * n)
    require(all(popcount(parent_word & row) % 2 == 0 for row in hz) and not member(parent_word, bx), "Invalid canary parent witness")
    require(popcount(parent_word) == code["parent"]["exact_distance"] == parent_floor == 8, "Canary parent distance not bracketed")
    raw = upper["witness"]
    require(raw["parent_support"] == distance["folded_witness"]["parent_support"], "Canary witness support mismatch")
    x, z = fold(vector(raw["parent_support"], 2 * n), reps, pi)
    require(sorted(raw["x_sites"]) == support(x & ~z) and sorted(raw["z_sites"]) == support(z & ~x) and sorted(raw["y_sites"]) == support(x & z), "Canary witness Pauli annotation mismatch")
    require(raw["actual_symbol_weight"] == popcount(x | z) == 7 and raw["actual_y"] == popcount(x & z) and raw["actual_single"] == popcount(x ^ z), "Canary witness weight mismatch")
    expanded = set()
    for item in upper["all_witness_actions"]:
        actions = item["actions"]
        require(len(actions) == 7 and len({a // 3 for a in actions}) == 7 and all(type(a) is int and 0 <= a < 3 * n for a in actions), "Invalid canary action support")
        require(min(actions) == item["root_action"] and item["root_action"] in roots, "Wrong canary witness root")
        word = 0
        for a in actions:
            site, symbol = divmod(a, 3)
            if symbol != 1:
                word |= 1 << reps[site]
            if symbol != 0:
                word |= 1 << pi[reps[site]]
        require(all(popcount(word & row) % 2 == 0 for row in hz) and not member(word, bx), "Invalid canary shell logical")
        for _ in range(13):
            expanded.add(tuple(sorted(actions)))
            actions = [action_tau[a] for a in actions]
    require(len(expanded) == certificate["weight7_census_crosscheck"]["translation_closure_words"] == 156, "Canary shell census mismatch")
    return lower, proof


def validate_case(root, entry):
    code = read(referenced(root, entry["definition"]))
    distance = read(referenced(root, entry["distance_record"]))
    parent = referenced(root, entry["parent_cpm"])
    name, p, ell, _, _, hx, hz = load_parent(parent)
    require(code["schema"] == "plain-folded-pp-code-v1", "Wrong code schema")
    require(code["task_id"] == name == entry["task_id"] == distance["task_id"], "Code identity mismatch")
    require(code["J"] == entry["J"] == 3 and code["L"] == entry["L"] == ell and code["P"] == entry["P"] == p, "Family mismatch")
    n = p * ell // 2
    bx, bz = basis(hx), basis(hz)
    require(all(popcount(x & z) % 2 == 0 for x in hx for z in hz), "Parent checks do not commute")
    require(code["parent"]["n"] == 2 * n and code["parent"]["k"] == 2 * n - len(bx) - len(bz), "Parent rank mismatch")
    require(code["parent"]["cpm_sha256"] == sha(parent), "Parent hash mismatch")
    sigma, b = code["plain_involution"]["sigma"], code["plain_involution"]["B"]
    require(sorted(sigma) == list(range(ell)) and len(b) == ell, "Invalid block map")
    require(all(type(v) is int and 0 <= v < p for v in b), "Invalid offsets")
    pi = [((q // ell - b[sigma[q % ell]]) % p) * ell + sigma[q % ell] for q in range(2 * n)]
    tau = [((q // ell + 1) % p) * ell + q % ell for q in range(2 * n)]
    require(sorted(pi) == list(range(2 * n)), "Invalid qubit map")
    require(all(pi[q] != q and pi[pi[q]] == q and pi[tau[q]] == tau[pi[q]] for q in range(2 * n)), "Not a fixed-point-free plain involution")
    require(len(bx) == len(bz) and all(member(permute(x, pi), bz) for x in hx), "Fold does not interchange check spaces")
    require(all(member(permute(x, tau), bx) for x in hx) and all(member(permute(z, tau), bz) for z in hz), "Translation does not preserve checks")
    reps = [q for q in range(2 * n) if q < pi[q]]
    require(code["fold_representatives"] == reps, "Fold representative mismatch")
    require(code["fold_partners"] == [pi[q] for q in reps], "Fold partner mismatch")
    checks = [fold(word, reps, pi) for word in hx]
    expected = [dict(x=support(x), z=support(z), pauli_weight=popcount(x | z)) for x, z in checks]
    require(code["checks"] == expected, "Explicit checks do not reconstruct")
    require(all((popcount(x & v) + popcount(z & u)) % 2 == 0 for x, z in checks for u, v in checks), "Folded checks anticommute")
    folded_basis = basis(x | (z << n) for x, z in checks)
    require(code["n"] == entry["n"] == n and code["k"] == entry["k"] == n - len(folded_basis), "Folded rank mismatch")
    require(len(folded_basis) == len(bx), "Folded stabilizer map lost rank")
    require(code["independent_check_indices"] == independent_indices([x | (z << n) for x, z in checks]), "Independent-check indices mismatch")
    require(code["max_check_weight"] == entry["max_check_weight"] == max(popcount(x | z) for x, z in checks), "Check weight mismatch")
    require(code["pauli_convention"] == "X on x only, Z on z only, Y on x intersect z; Y counts once.", "Pauli convention mismatch")

    if distance.get("evidence_variant") == "p13_canary_v1":
        lower, proof = validate_p13_evidence(root, entry, code, distance, hx, hz, reps, pi, tau)
    else:
        lower, proof = validate_ladder_evidence(root, entry, code, distance, parent, hx, hz, bx, bz, reps, pi, tau, n, name, p, ell)

    witness = distance["folded_witness"]
    parent_word = vector(witness["parent_support"], 2 * n)
    x, z = fold(parent_word, reps, pi)
    require(witness["x"] == support(x) and witness["z"] == support(z), "Witness coordinate convention mismatch")
    require(all((popcount(x & v) + popcount(z & u)) % 2 == 0 for u, v in checks), "Folded witness has syndrome")
    require(not member(x | (z << n), folded_basis), "Folded witness is a stabilizer")
    distance_exact = popcount(x | z)
    if "heuristic_witness_record" in distance:
        record = external(distance["heuristic_witness_record"])
        require(record["schema"] == "plain-folded-heuristic-witness-v1" and record["no_lower_bound_claim"] is True, "Wrong heuristic evidence type")
        require(record["task_id"] == name and record["P"] == p, "Heuristic witness identity mismatch")
        raw = record["witness"]
        require(raw["parent_support"] == witness["parent_support"] and int(raw["folded_word"], 16) == (x | (z << n)), "Heuristic witness support mismatch")
        require(raw["parent_weight"] == popcount(parent_word) and raw["actual_symbol_weight"] == distance_exact and raw["actual_y"] == popcount(x & z) and raw["actual_single"] == popcount(x ^ z) and raw["parity"] == distance_exact % 2, "Heuristic witness weight mismatch")
        require(raw["x_sites"] == support(x & ~z) and raw["z_sites"] == support(z & ~x) and raw["y_sites"] == support(x & z), "Heuristic witness Pauli annotation mismatch")
        require(all(popcount(parent_word & row) % 2 == 0 for row in hz) and not member(parent_word, bx), "Invalid heuristic parent logical witness")
        for field, expected_hash in (("heuristic_witness_source", distance["heuristic_witness_record"]["sha256"]), ("heuristic_witness_input", record["case_sha256"])):
            source = proof.get(field, {})
            require(source.get("sha256") == expected_hash, "Heuristic provenance hash mismatch: " + field)
    require(distance_exact == lower["max_symbol_weight"] + 1, "Exclusion and witness do not give exact distance")
    require(distance_exact == distance["lower_bound"] == distance["upper_bound"] == distance["exact_distance"] == entry["d"] == code["exact_distance"], "Exact distance mismatch")
    require(distance["status"] == entry["distance_status"] == "exact", "Nonexact entry in exact catalogue")
    return code


def validate_ladder_evidence(root, entry, code, distance, parent, hx, hz, bx, bz, reps, pi, tau, n, name, p, ell):
    eta = code["verification_symmetry"]["reflection_eta"]
    require(sorted(eta) == list(range(ell)), "Invalid reflection map")
    gamma = [(-(q // ell) % p) * ell + eta[q % ell] for q in range(2 * n)]
    require(all(gamma[gamma[q]] == q and gamma[pi[q]] == pi[gamma[q]] for q in range(2 * n)), "Reflection/fold incompatibility")
    require(all(member(permute(x, gamma), bx) for x in hx) and all(member(permute(z, gamma), bz) for z in hz), "Reflection does not preserve checks")
    translation_action, reflection_action = action(tau, reps, pi), action(gamma, reps, pi)

    require(distance["schema"] == "plain-folded-pp-distance-record-v1", "Wrong distance schema")
    require(distance["parent_cpm_sha256"] == sha(parent), "Distance evidence belongs to another parent")
    parent_lower = external(distance["parent_exclusion"])
    require((parent_lower["instance"], parent_lower["n"], parent_lower["P"], parent_lower["base_columns"]) == (name, 2 * n, p, ell), "Parent evidence identity mismatch")
    require(parent_lower["mode"] == "css" and parent_lower["side"] == "X", "Wrong parent search sector")
    require(parent_lower["complete"] is True and parent_lower["found"] is False and parent_lower["witness"] is None, "Nonterminal parent exclusion")
    require(parent_lower["qc_root_reduction"] is True and parent_lower["root_start"] == 0 and parent_lower["root_end"] == ell and sorted(parent_lower["completed_roots"]) == list(range(ell)), "Incomplete parent root coverage")
    floor = parent_lower["effective_max_weight"] + 1
    if parent_lower.get("kernel_even_weight"):
        require(member((1 << (2 * n)) - 1, bz), "Unjustified parent parity pruning")
        floor += floor % 2
    parent_witness = vector(distance["parent_witness_support"], 2 * n)
    require(all(popcount(parent_witness & row) % 2 == 0 for row in hz) and not member(parent_witness, bx), "Invalid parent logical witness")
    require(floor == popcount(parent_witness) == code["parent"]["exact_distance"], "Parent distance not bracketed")

    if distance.get("evidence_variant") == "prefix_partition_v1":
        return validate_prefix_evidence(root, code, distance, floor, translation_action, reflection_action)

    lower = external(distance["folded_exclusion"])
    require(lower["schema"] == "folded-plain-symbol-frontier-distance-v1" and lower["search_mode"] == "frontier", "Wrong folded search mode")
    require((lower["parent_n"], lower["folded_n"], lower["folded_k"], lower["parent_distance"]) == (2 * n, n, code["k"], floor), "Folded exclusion parameters mismatch")
    require(lower["complete"] is True and lower["found"] is False and lower["witness"] is None, "Nonterminal folded exclusion")
    roots = lower["root_action_end"]
    require(roots in (6, 12) and lower["root_action_start"] == 0, "Invalid folded root interval")
    generators = [translation_action] + ([reflection_action] if roots == 6 else [])
    require(orbit_roots(generators) == list(range(roots)), "Symmetry roots do not cover Pauli actions")
    require(lower["completed_root_count"] == roots and sorted(lower["completed_root_actions"]) == list(range(roots)), "Incomplete folded root coverage")
    proof = external(distance["provenance"])
    require(proof["input_parent_sha256"] == sha(parent) and proof["result_sha256"] == distance["folded_exclusion"]["sha256"], "Folded provenance mismatch")
    require(proof["import_validation"] == "passed", "Missing import validation")
    for field, evidence_ref in (("folded_source", "folded_exclusion"), ("parent_source", "parent_exclusion")):
        source = proof.get(field, {})
        require(source.get("sha256") == distance[evidence_ref]["sha256"], "Original evidence hash mismatch: " + field)
    solver_hash = proof.get("solver_source_sha256", "")
    require(len(solver_hash) == 64 and set(solver_hash) <= set("0123456789abcdef"), "Missing solver source hash")
    if proof["generation"] in ("v1", "v2"):
        require(proof["solver_input_hashes"]["parent.cpm"] == sha(parent) and proof["solver_input_hashes"]["solver.cpp"] == solver_hash, "Original invocation input/source mismatch")

    return lower, proof


def prefix_fingerprint(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def digest(value):
    require(isinstance(value, str) and len(value) == 64 and set(value) <= set("0123456789abcdef"),
            "Invalid prefix provenance digest")
    return value


def prefix_source(source, expected=None):
    require(isinstance(source, dict), "Missing prefix source provenance")
    value = digest(source.get("sha256"))
    require(expected is None or value == expected, "Prefix source provenance hash mismatch")


def prefix_options(result, code, floor, action_root):
    require(result.get("schema") == "plain-folded-prefix-search-v1", "Wrong prefix search schema")
    require((result.get("parent_n"), result.get("folded_n"), result.get("folded_k"), result.get("parent_distance")) ==
            (2 * code["n"], code["n"], code["k"], floor), "Prefix result parameters/parent floor mismatch")
    require(result.get("max_symbol_weight") == result.get("target_symbol_weight") == 17 and
            result.get("target_y") == result.get("target_single") == result.get("target_parent_hamming_weight") == -1,
            "Restricted prefix search shell")
    require(result.get("root_action_start") == action_root and result.get("root_action_end") == action_root + 1,
            "Prefix root interval mismatch")
    require(result.get("class_priority") == "250134" and result.get("threads") == 1 and result.get("max_states") == 0,
            "Prefix priority/thread/state-limit mismatch")
    for field in ("orbit_order", "experimental_action_packing", "experimental_family_capacity",
                  "experimental_dynamic_capacity", "experimental_type_budget"):
        require(result.get(field) is True, "Prefix exact-search option mismatch: " + field)


def prefix_node(node, action_root, n):
    require(isinstance(node, dict) and node.get("root_action") == action_root, "Prefix node root mismatch")
    path, actions = node.get("branch_indices"), node.get("actions")
    require(isinstance(path, list) and len(path) == 2 and all(type(i) is int and i >= 0 for i in path),
            "Invalid prefix branch path")
    require(isinstance(actions, list) and len(actions) == 3 and actions[0] == action_root and
            all(type(a) is int and 0 <= a < 3 * n for a in actions) and len({a // 3 for a in actions}) == 3,
            "Invalid prefix actions")
    y = sum(a % 3 == 2 for a in actions)
    require(node.get("y_count") == y and node.get("single_count") == 3 - y, "Prefix symbol counts mismatch")
    return dict(root_action=action_root, branch_indices=path, actions=actions, y_count=y, single_count=3 - y)


def validate_prefix_evidence(root, code, distance, floor, translation_action, reflection_action):
    """Check a prefix-partition exclusion bundle.

Each splitter frontier is checked, and the shard summary is checked against
the partition leaves. Source, build and replay records are checked as hashes.
The solver is not run.
"""
    p, n = code["P"], code["n"]
    require(p in (97, 109, 113) and floor > 17, "Prefix Y-root reduction needs the verified parent floor > 17")
    require(orbit_roots([translation_action, reflection_action]) == list(range(6)),
            "Prefix symmetry does not give the six recorded classes")
    require(all(g[a] % 3 == 2 for g in (translation_action, reflection_action) for a in range(2, 3 * n, 3)),
            "Prefix symmetry does not preserve Y symbols")
    # A folded logical of symbol weight w <= 17 lifts to a parent logical of
    # weight w + y >= floor > 17, so y >= 1. Under Y-first class order its
    # minimum action class has root 2 or 5.
    bundle = external(distance["folded_exclusion"])
    require(bundle.get("schema") == "plain-folded-prefix-exclusion-bundle-v1", "Wrong prefix bundle schema")
    require((bundle.get("task_id"), bundle.get("P"), bundle.get("parent_n"), bundle.get("folded_n"),
             bundle.get("folded_k"), bundle.get("parent_distance")) ==
            (code["task_id"], p, 2 * n, n, code["k"], floor), "Prefix bundle identity/parent floor mismatch")
    require(bundle.get("max_symbol_weight") == 17 and bundle.get("complete") is True and
            bundle.get("found") is False and bundle.get("witness") is None, "Nonterminal prefix bundle")
    require(bundle.get("class_priority") == "250134" and bundle.get("root_actions") == [2, 5] and
            bundle.get("split_depth") == 2 and bundle.get("required_shards") == bundle.get("completed_shards") == 270,
            "Wrong prefix coverage contract")
    manifest_hash, shards_hash = digest(bundle.get("source_manifest_sha256")), digest(bundle.get("source_shards_sha256"))
    binary_hash = digest(bundle.get("binary_sha256"))
    sources = bundle.get("solver_sources_sha256")
    require(isinstance(sources, dict) and set(sources) == {
        "solver/solver.cpp", "solver/sparse_cpm_distance_core.hpp", "solver/exact_packing_bound.hpp"},
        "Incomplete prefix solver source/header inventory")
    for value in sources.values():
        digest(value)
    proof = external(distance["provenance"])
    require(proof.get("schema") == "plain-folded-pp-import-provenance-v1" and
            proof.get("generation") == "prefix_partition_v1" and
            proof.get("import_validation") == "passed", "Missing prefix import validation")
    require(proof.get("input_parent_sha256") == distance["parent_cpm_sha256"] and
            proof.get("result_sha256") == distance["folded_exclusion"]["sha256"] and
            proof.get("source_inputs_sha256") == sources and proof.get("solver_source_sha256") == sources["solver/solver.cpp"],
            "Prefix provenance identity mismatch")
    require("folded_source" not in proof, "Prefix bundle is not an original full-root result")
    for field, expected in (("parent_source", distance["parent_exclusion"]["sha256"]),
                            ("source_manifest", manifest_hash), ("source_shards", shards_hash),
                            ("source_status", None), ("validator", None)):
        prefix_source(proof.get(field), expected)
    build = bundle.get("build", {})
    key = build.get("key", {})
    require(build.get("returncode") == 0 and build.get("binary_sha256") == binary_hash and
            build.get("source_inputs_sha256") == key.get("source_inputs_sha256") == sources,
            "Prefix build source/binary mismatch")
    require(key.get("flags") == ["-O3", "-DNDEBUG", "-std=c++17", "-pthread"] and
            key.get("platform") == "Linux" and all(isinstance(key.get(field), str) and key[field]
                for field in ("compiler", "compiler_identity", "machine")) and
            build.get("compiler_identity") == key.get("compiler_identity"), "Prefix build options/identity mismatch")
    prefix_source(build.get("source_receipt"))
    replay = bundle.get("partition_replay", {})
    require(replay.get("schema") == "plain-folded-prefix-partition-replay-v1" and replay.get("verified") is True and
            replay.get("result") is True and replay.get("manifest_sha256") == manifest_hash and
            replay.get("shards_sha256") == shards_hash and replay.get("binary_sha256") == binary_hash,
            "Prefix partition replay is missing, failed, or mismatched")

    coverage = bundle.get("coverage")
    require(isinstance(coverage, list) and [row.get("root_action") for row in coverage] == [2, 5],
            "Missing or duplicate prefix root coverage")
    expected_nodes = []
    for row in coverage:
        action_root = row["root_action"]
        result = external(row["result"])
        require(row.get("P") == p and row.get("split_depth") == 2 and row.get("sha256") == row["result"]["sha256"] and
                row.get("file") == "coverage/p%d_r%d_d2.json" % (p, action_root), "Prefix coverage identity mismatch")
        prefix_options(result, code, floor, action_root)
        require(result.get("search_mode") == "split" and result.get("split_depth") == 2 and
                result.get("partition_complete") is True and result.get("complete") is False and
                result.get("found") is False and result.get("witness") is None and result.get("interrupted") is False and
                result.get("prefix_reached") is True and result.get("prefix_indices") == [] and
                result.get("completed_root_actions") == [action_root] and result.get("completed_root_count") == 1,
                "Incomplete or incorrectly labelled prefix partition")
        require(result.get("early_terminals") == [] and row.get("terminal_count") == 0,
                "Unsupported early terminal in prefix coverage")
        require(isinstance(result.get("prefixes"), list), "Missing prefix frontier")
        nodes = [prefix_node(node, action_root, n) for node in result["prefixes"]]
        paths = [tuple(node["branch_indices"]) for node in nodes]
        require(len(paths) == len(set(paths)), "Duplicate prefix partition leaf")
        require(row.get("prefix_count") == len(nodes) == (180 if action_root == 2 else 90),
                "Missing prefix partition leaves")
        payload = dict(prefixes=nodes, early_terminals=[])
        require(prefix_fingerprint(payload) == row.get("partition_fingerprint"), "Prefix partition fingerprint mismatch")
        expected_nodes.extend((row, node) for node in nodes)

    # Shard ids are recomputed from the partition leaves, in order, and compared
    # with the summary's digest of the id list.
    summary = bundle.get("shards_summary", {})
    ids = ["p%d_r%d_%s" % (p, node["root_action"], prefix_fingerprint(dict(
        P=p, root_action=node["root_action"], branch_indices=node["branch_indices"]))[:16])
        for _, node in expected_nodes]
    require(len(ids) == len(set(ids)) == summary.get("count") == 270 and
            summary.get("first_index") == (97, 109, 113).index(p) * 270 and
            summary.get("shard_ids_sha256") == hashlib.sha256("\n".join(ids).encode()).hexdigest(),
            "Missing, duplicate, or mismatched prefix shard")
    digest(summary.get("result_sha256s_sha256"))
    require(summary.get("all_receipts_finished") is True, "Nonterminal prefix receipt cannot establish exclusion")
    require(summary.get("all_results_exclude") is True, "Incomplete prefix result cannot establish exclusion")
    seconds = summary.get("max_solver_seconds")
    require(type(seconds) in (int, float) and 0 < seconds <= 1200, "Prefix solver budget mismatch")
    return bundle, proof


def validate_catalogue(root=DEFAULT):
    root = root.resolve()
    catalogue = read(root / "catalogue.json")
    require(catalogue["schema"] == "plain-folded-pp-catalogue-v1", "Wrong catalogue schema")
    entries = catalogue["codes"]
    require(len(entries) == len({r["task_id"] for r in entries}) == catalogue["exact_count"], "Duplicate or missing catalogue entries")
    checksums(root)
    require({entry["definition"]["path"] for entry in entries} == {str(p.relative_to(root)) for p in (root / "instances").glob("*.json")}, "Uncatalogued code definition")
    for entry in entries:
        validate_case(root, entry)
    return len(entries)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory", type=Path, default=DEFAULT)
    args = parser.parse_args()
    print("OK: %d exact plain-fold definitions and evidence records" % validate_catalogue(args.directory))
