#!/usr/bin/env python3
"""Validate the repository: checksums, code definitions, witnesses, distance records and figure tables."""

from __future__ import annotations

import csv
import hashlib
import itertools
import json
import math
import os
import re
import shlex
import subprocess
from pathlib import Path, PurePosixPath
import sys
import tempfile
import zipfile

from catalogue_files import LOCAL_EVIDENCE
from validate_plain_fold_families import validate_catalogue as validate_plain_catalogue
from validate_reverse_fold import validate_all as validate_reverse_folds
from validate_reverse_fold_j4l10_parents import validate_catalogue as validate_reverse_parents


ROOT = Path(__file__).resolve().parents[1]


def fail(message: str) -> None:
    raise ValueError(message)


def cpm_check_rows(exponents: list[list[int]], P: int, L: int) -> list[int]:
    """Rows of one CSS check matrix as bitsets: row (i,t) meets column ((t - E[i][b]) mod P)*L + b."""
    return [sum(1 << (((t - row[b]) % P) * L + b) for b in range(L)) for row in exponents for t in range(P)]


def gf2_rank(rows: list[int]) -> int:
    pivots: dict[int, int] = {}
    for row in rows:
        while row:
            top = row.bit_length() - 1
            if top not in pivots:
                pivots[top] = row
                break
            row ^= pivots[top]
    return len(pivots)


def has_cycle(exponents: list[list[int]], P: int, length: int) -> bool:
    """Whether the Tanner graph has a cycle of this length (the exponent-sum condition in the README)."""
    J, L, m = len(exponents), len(exponents[0]), length // 2
    def closed(seq: tuple[int, ...]) -> bool:
        return all(seq[j] != seq[(j + 1) % m] for j in range(m))
    row_walks = [w for w in itertools.product(range(J), repeat=m) if closed(w)]
    block_walks = [w for w in itertools.product(range(L), repeat=m) if closed(w)]
    return any(sum(exponents[rows[j]][blocks[j]] - exponents[rows[(j + 1) % m]][blocks[j]] for j in range(m)) % P == 0
               for rows in row_walks for blocks in block_walks)


def tanner_girth(exponents: list[list[int]], P: int, limit: int = 10) -> int | None:
    return next((length for length in range(4, limit + 1, 2) if has_cycle(exponents, P, length)), None)


def validate_cpm_catalogue() -> int:
    """Rebuild every catalogued code by the codes/css/cpm_pp/README.md rules and check its parameters."""
    catalogue = ROOT / "codes/css/cpm_pp/paper_catalogue.csv"
    rows = list(csv.DictReader(catalogue.open(newline="")))
    seen: set[str] = set()
    for row in rows:
        destination = row["destination"]
        if destination in seen:
            fail(f"duplicate CPM destination: {destination}")
        seen.add(destination)
        path = ROOT / "codes/css/cpm_pp" / destination
        where = path.relative_to(ROOT)
        lines = path.read_text().splitlines()
        if len(lines) < 3 or lines[0] != "CPM_CSS_V1":
            fail(f"invalid CPM_CSS_V1 file: {where}")
        header = lines[1].split()
        if len(header) != 5:
            fail(f"invalid CPM header: {where}")
        _, p, ell, jx, jz = header
        expected = (row["P"], row["L"], row["J"], row["J"])
        if (p, ell, jx, jz) != expected:
            fail(f"catalogue/header mismatch in {where}: {(p, ell, jx, jz)} != {expected}")
        P, L, J = int(p), int(ell), int(jx)
        exponents = [[int(value) for value in line.split()] for line in lines[2:] if line.strip()]
        if len(exponents) != 2 * J or any(len(line) != L or not all(0 <= value < P for value in line) for line in exponents):
            fail(f"{where}: expected {2 * J} rows of {L} exponents in 0..{P - 1}")
        E, D = exponents[:J], exponents[J:]
        hx, hz = cpm_check_rows(E, P, L), cpm_check_rows(D, P, L)
        if any((x & z).bit_count() % 2 for x in hx for z in hz):
            fail(f"{where}: X and Z checks do not commute")
        n = L * P
        k = n - gf2_rank(hx) - gf2_rank(hz)
        if n != int(row["n"]):
            fail(f"{where}: n {n} != catalogue {row['n']}")
        if k != int(row["k"]):
            fail(f"{where}: k {k} != catalogue {row['k']}")
        girths = (tanner_girth(E, P), tanner_girth(D, P))
        if girths != (int(row["girth"]),) * 2:
            fail(f"{where}: Tanner girths {girths} != catalogue girth {row['girth']}")
    return len(rows)


def validate_exact_interval_witnesses() -> int:
    """Each exact record in the J = 4, L = 12 interval file needs its CPM definition in codes/css/cpm_pp,
    found by hash, and a stored witness that is a logical of that code with the recorded weight."""
    base = ROOT / "codes/css/cpm_pp/distance/intervals"
    records = json.loads((base / "intervals.json").read_text())["records"]
    definitions = {hashlib.sha256(path.read_bytes()).hexdigest(): path
                   for path in (ROOT / "codes/css/cpm_pp/instances").glob("*.cpm")}
    checked = 0
    for record in records:
        if not record["distance_exact"]:
            continue
        path = definitions.get(record["candidate_sha256"])
        if path is None:
            fail(f"exact interval record {record['instance']} has no definition in codes/css/cpm_pp")
        tokens = path.read_text().split()
        P, L, J = int(tokens[2]), int(tokens[3]), int(tokens[4])
        values = [int(value) for value in tokens[6:]]
        E, D = [values[i * L:(i + 1) * L] for i in range(J)], [values[(J + i) * L:(J + i + 1) * L] for i in range(J)]
        hx, hz = cpm_check_rows(E, P, L), cpm_check_rows(D, P, L)
        witness = json.loads((base / record["upper_certificate_path"]).read_text())
        checks, stabilizers = (hz, hx) if witness["side"] == "X" else (hx, hz)
        support = witness["witness"]["support"]
        vector = sum(1 << q for q in support)
        if (witness["instance"] != record["instance"] or len(set(support)) != len(support)
                or len(support) != record["distance_upper"] or witness["witness"]["weight"] != record["distance_upper"]
                or any((vector & row).bit_count() % 2 for row in checks)
                or gf2_rank(stabilizers + [vector]) == gf2_rank(stabilizers)):
            fail(f"exact interval record {record['instance']}: witness is not a weight-{record['distance_upper']} logical")
        checked += 1
    return checked


def read_cpm_checks(path: Path) -> tuple[int, int, list[int], list[int]]:
    """P, L and the X and Z check rows of a CPM_CSS_V1 file, read as whitespace tokens."""
    tokens = path.read_text().split()
    P, L, jx, jz = (int(value) for value in tokens[2:6])
    values = [int(value) for value in tokens[6:]]
    E = [values[i * L:(i + 1) * L] for i in range(jx)]
    D = [values[(jx + i) * L:(jx + i + 1) * L] for i in range(jz)]
    return P, L, cpm_check_rows(E, P, L), cpm_check_rows(D, P, L)


def is_css_logical(support: list[int], side: str, hx: list[int], hz: list[int]) -> bool:
    """side X: in ker(H_Z) and outside rowspace(H_X); side Z: the same with X and Z exchanged."""
    if side not in ("X", "Z") or len(set(support)) != len(support):
        return False
    checks, stabilizers = (hz, hx) if side == "X" else (hx, hz)
    vector = sum(1 << q for q in support)
    return (not any((vector & row).bit_count() % 2 for row in checks)
            and gf2_rank(stabilizers + [vector]) > gf2_rank(stabilizers))


def validate_supplement_logicals() -> int:
    """Each supplement record that stores its logicals needs its .cpm definition in codes/css/cpm_pp, found by
    hash, with the recorded parameters. Both logicals must have the recorded weight, and the X/Z swap
    q = t*L + b -> ((offsets[b] - t) mod P)*L + sigma[b] must map rowspace(H_X) onto rowspace(H_Z)."""
    definitions = {hashlib.sha256(path.read_bytes()).hexdigest(): path
                   for path in (ROOT / "codes/css/cpm_pp/instances").glob("*.cpm")}
    checked = 0
    for source in sorted((ROOT / "codes/css/cpm_pp/distance").glob("*.json")):
        for record in json.loads(source.read_text())["records"]:
            if "x_logical_support" not in record:
                continue
            name = record["instance"]
            path = definitions.get(record["cpm_sha256"])
            if path is None:
                fail(f"supplement record {name} has no definition in codes/css/cpm_pp")
            P, L, hx, hz = read_cpm_checks(path)
            n = P * L
            if (record["n"], record["k"], record["P"], record["L"], record["J"] * P) != (
                    n, n - gf2_rank(hx) - gf2_rank(hz), P, L, len(hx)):
                fail(f"supplement record {name}: parameters do not match {path.relative_to(ROOT)}")
            for side in ("X", "Z"):
                support = record[f"{side.lower()}_logical_support"]
                if len(support) != record["distance"] or not is_css_logical(support, side, hx, hz):
                    fail(f"supplement record {name}: stored {side} logical is not a weight-{record['distance']} logical")
            sigma, offsets = record["xz_swap"]["sigma"], record["xz_swap"]["offsets"]
            image = [((offsets[q % L] - q // L) % P) * L + sigma[q % L] for q in range(n)]
            if sorted(image) != list(range(n)):
                fail(f"supplement record {name}: xz_swap is not a permutation")

            def moved(rows: list[int]) -> list[int]:
                return [sum(1 << image[q] for q in range(n) if row >> q & 1) for row in rows]

            for source_rows, target_rows in ((hx, hz), (hz, hx)):
                shifted = moved(source_rows)
                if not gf2_rank(shifted) == gf2_rank(target_rows) == gf2_rank(shifted + target_rows):
                    fail(f"supplement record {name}: xz_swap does not exchange the X and Z row spaces")
            checked += 1
    return checked


def validate_permanent_vectors() -> int:
    """Each J = 4, L = 12 interval record needs its definition, found by SHA-256, and both stored
    permanent vectors must be logicals of it. For an unresolved record the lighter one is the upper end."""
    base = ROOT / "codes/css/cpm_pp/distance/intervals"
    records = json.loads((base / "intervals.json").read_text())["records"]
    sources = [*(ROOT / "codes/css/cpm_pp/instances").glob("*.cpm"),
               *(ROOT / "decoding/code_capacity/inputs/cpm").glob("*.cpm"), *base.glob("*.cpm")]
    definitions = {hashlib.sha256(path.read_bytes()).hexdigest(): path for path in sources}
    permanents = {}
    for path in (base / "permanent").glob("*.json"):
        data = json.loads(path.read_text())
        permanents[data["instance"]] = data
    for record in records:
        name = record["instance"]
        path = definitions.get(record["candidate_sha256"])
        if path is None:
            fail(f"interval record {name} has no definition in the repository")
        P, L, hx, hz = read_cpm_checks(path)
        data = permanents.get(name)
        if data is None or (int(data["P"]), int(data["L"])) != (P, L):
            fail(f"interval record {name} has no matching permanent vectors")
        weights = []
        for side in ("X", "Z"):
            best = data[side]["best"]
            support = best["support"]
            layout = sorted(t * L + int(block) for block, positions in best["polynomial_supports"].items() for t in positions)
            if (best["side"] != side or support != layout or best["weight"] != len(support)
                    or not is_css_logical(support, side, hx, hz)):
                fail(f"interval record {name}: the {side} permanent vector is not a logical of its definition")
            weights.append(len(support))
        if not record["distance_exact"] and min(weights) != record["distance_upper"]:
            fail(f"interval record {name}: upper end {record['distance_upper']} is not the permanent weight {min(weights)}")
    return len(records)


SUPPLEMENT = "data/cpm_pp_frontier/exact_supplement.json"


def validate_supplement_evidence(path: Path | None = None) -> int:
    """Each exact supplement record that names evidence under codes/ must agree with it; return how many do."""
    records = json.loads((path or ROOT / SUPPLEMENT).read_text())["records"]
    linked = 0
    for r in records:
        evidence = r["evidence"]
        if evidence is None:
            continue
        name, target = r["instance"], ROOT / evidence
        if not evidence.startswith("codes/") or not target.exists():
            fail(f"supplement record {name}: evidence {evidence} is missing")
        if evidence.startswith("codes/reverse_fold/j4l10/distance/"):
            entry = next(e for e in json.loads((ROOT / "codes/reverse_fold/j4l10/parent_catalogue.json").read_text())["codes"]
                         if e["id"] == target.stem)
            source = json.loads(target.read_text())
            ok = (entry["n"], entry["k"], source["status"], source["exact_distance"]) == (r["n"], r["k"], "exact", r["distance"])
        elif evidence.startswith("codes/plain_fold/"):
            source = json.loads(target.read_text())
            summary = source["parent_exclusion"]["summary"]
            ok = (source["parent_cpm_sha256"] == r["parent_cpm_sha256"] and summary["n"] == r["n"]
                  and summary["complete"] is True and summary["found"] is False
                  and summary["max_weight"] == r["distance"] - 2 and summary["kernel_even_weight"] is True
                  and len(source["parent_witness_support"]) == r["distance"])
        elif target.is_dir():
            ok = target.parent.name == "constructions" and target.name == name
        else:
            found = [x for x in json.loads(target.read_text())["records"] if x["instance"] == name]
            ok = len(found) == 1 and (found[0]["n"], found[0]["k"], found[0]["distance_exact"]) == (r["n"], r["k"], True) \
                and found[0].get("distance", found[0].get("distance_upper")) == r["distance"]
        if not ok:
            fail(f"supplement record {name} does not agree with its evidence {evidence}")
        linked += 1
    return linked


def validate_construction_witnesses() -> int:
    """Every stored witness in codes/css/cpm_pp/distance/constructions must be a logical of the code in its
    folder with its recorded weight, and each supplement record's witness hashes must name such files."""
    base = ROOT / "codes/css/cpm_pp/distance/constructions"
    checked = 0
    by_hash: dict[str, tuple[str, int]] = {}
    folders = {}
    for folder in sorted(base.glob("*/")):
        code = folder / "candidate.cpm"
        P, L, hx, hz = read_cpm_checks(code)
        folders[folder.name] = hashlib.sha256(code.read_bytes()).hexdigest()
        for path in sorted(folder.rglob("*.json")):
            where = path.relative_to(ROOT)
            data = json.loads(path.read_text())
            if not isinstance(data, dict):
                continue
            entries = []
            witness = data.get("witness")
            if isinstance(witness, dict) and witness.get("support"):
                if witness["weight"] != len(witness["support"]):
                    fail(f"{where}: witness weight {witness['weight']} != support size")
                entries.append((data["side"], witness["support"]))
            entries += [(vector["side"], vector["support"]) for vector in data.get("vectors", []) if "support" in vector]
            for side, support in entries:
                if not is_css_logical(support, side, hx, hz):
                    fail(f"{where}: stored {side} witness is not a logical of the folder's code")
                checked += 1
            if isinstance(witness, dict) and witness.get("support"):
                by_hash[hashlib.sha256(path.read_bytes()).hexdigest()] = (data["side"], len(witness["support"]))
    for record in json.loads((ROOT / SUPPLEMENT).read_text())["records"]:
        if "witness_X_sha256" in record:
            instance = record["instance"]
            if (folders.get(instance) != record["candidate_sha256"]
                    or record["evidence"] != str((base / instance).relative_to(ROOT))):
                fail(f"supplement record {instance} has no construction folder with its candidate")
            for side in ("X", "Z"):
                if by_hash.get(record[f"witness_{side}_sha256"]) != (side, record["distance"]):
                    fail(f"supplement record {instance}: witness_{side}_sha256 names no weight-{record['distance']} {side} witness")
    return checked


def repository_files():
    """Skip local tooling and the local evidence directories that .gitignore excludes."""
    excluded = {".git", ".venv", "venv", "generated", "__pycache__", "work", ".pytest_cache", ".ruff_cache", ".claude", ".worktrees", "worktrees"}
    for directory, names, files in os.walk(ROOT):
        base = Path(directory)
        names[:] = [name for name in names if name not in excluded and name not in LOCAL_EVIDENCE]
        for name in files:
            yield base / name


MAX_FILE_BYTES = 1024 * 1024


def tracked_files() -> list[str] | None:
    """Paths Git tracks under ROOT, or None outside a Git checkout."""
    try:
        out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT, capture_output=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        return None
    return [p.decode() for p in out.split(b"\0") if p]


def validate_shared_files() -> int:
    """No tracked file lies under a local evidence or output directory or exceeds 1 MiB.

    Outside a Git checkout the files on disk are checked for size instead.
    """
    paths = tracked_files()
    if paths is None:
        paths = [str(p.relative_to(ROOT)) for p in repository_files()]
    for relative in paths:
        folders = set(PurePosixPath(relative).parts[:-1])
        if folders & (LOCAL_EVIDENCE | {"generated"}):
            fail(f"{relative}: local evidence or generated output is tracked")
        path = ROOT / relative
        if path.is_file() and path.stat().st_size > MAX_FILE_BYTES:
            fail(f"{relative}: larger than 1 MiB")
    return len(paths)


def contained_file(base: Path, relative: str) -> Path:
    path = (base / relative).resolve()
    if not relative or Path(relative).is_absolute() or not path.is_relative_to(base.resolve()) or not path.is_file():
        fail(f"missing or unsafe file path: {base / relative}")
    return path


def checksum_inventory(manifest: Path) -> set[Path]:
    base = ROOT if manifest == ROOT / "codes/css/cpm_pp/SHA256SUMS" else manifest.parent
    paths = set()
    for line in manifest.read_text().splitlines():
        if not line.strip():
            continue
        expected, relative = line.split(maxsplit=1)
        path = contained_file(base, relative)
        if path in paths:
            fail(f"duplicate checksum entry: {path}")
        paths.add(path)
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            fail(f"SHA-256 mismatch: {path.relative_to(ROOT.resolve())}")
    return paths


DATA_SUFFIXES = {".json", ".cpm", ".csv", ".tsv", ".npz", ".html"}


def validate_sha256s() -> int:
    """Check every manifest, and that every tracked data file outside scripts/ is listed in one."""
    paths = tracked_files()
    files = [ROOT / p for p in paths] if paths is not None else list(repository_files())
    covered: set[Path] = set()
    count = 0
    for manifest in (p for p in files if p.name == "SHA256SUMS"):
        listed = checksum_inventory(manifest)
        covered |= listed
        count += len(listed)
    for path in files:
        if (path.suffix in DATA_SUFFIXES and path.relative_to(ROOT).parts[0] != "scripts"
                and path.resolve() not in covered):
            fail(f"{path.relative_to(ROOT)} is not listed in any SHA256SUMS")
    return count


# Result counts that make validate expects; a different count fails.
EXPECTED_COUNTS = {
    "exact interval witnesses": 1,
    "supplement logical records": 1,
    "permanent-vector records": 3,
    "construction witnesses": 16,
    "supplement records linked to evidence": 14,
}


def check_count(name: str, got: int) -> int:
    if got != EXPECTED_COUNTS[name]:
        fail(f"expected {EXPECTED_COUNTS[name]} {name}, found {got}")
    return got


# Tables written by the frontier recipe beside its figure.
GENERATED_TABLES = (
    "cpm_pp_distance_frontier.csv",
    "cpm_pp_distance_exact_off_frontier.csv",
    "cpm_pp_distance_bounds.csv",
    "cpm_pp_distance_frontier_manifest.json",
)


def validate_generated_tables() -> int:
    """Compare the tracked frontier tables with a fresh regeneration.

    The command is read from the make recipe for the frontier figure and run
    with --tables-only into a temporary directory.  Each table must match the
    tracked copy in data/cpm_pp_frontier byte for byte.
    """
    target = "generated/cpm_pp_distance_frontier.pdf"
    probe = subprocess.run(["make", "-n", "-B", target], cwd=ROOT,
                           capture_output=True, text=True)
    if probe.returncode != 0:
        fail(f"no make rule for {target!r}, so the frontier tables cannot be rechecked")
    # `make -n` prints one command per recipe line, continued with a trailing
    # backslash.  Only the command that runs the frontier script is used.
    commands, current = [], []
    for line in probe.stdout.splitlines():
        current.append(line)
        if not line.rstrip().endswith("\\"):
            commands.append("\n".join(current))
            current = []
    script = "scripts/plot_cpm_pp_distance_frontier.py"
    matching = [c for c in commands if script in c]
    if len(matching) != 1:
        fail(f"expected one {script} command in the {target!r} recipe, found {len(matching)}")
    recipe = matching[0].strip()
    if "--output-dir generated" not in recipe:
        fail("the frontier recipe does not write its tables to --output-dir generated")
    with tempfile.TemporaryDirectory() as temp:
        # Run with this validator's interpreter.
        command = re.sub(r"^\S+", shlex.quote(sys.executable), recipe, count=1)
        command = command.replace("--output-dir generated",
                                  f"--output-dir {shlex.quote(temp)} --tables-only")
        run = subprocess.run(command, shell=True, cwd=ROOT,
                             capture_output=True, text=True)
        if run.returncode != 0:
            fail(f"the frontier tables could not be regenerated: {run.stderr.strip()}")
        for name in GENERATED_TABLES:
            tracked = ROOT / "data/cpm_pp_frontier" / name
            if not tracked.is_file():
                fail(f"tracked frontier table is missing: {name}")
            if (Path(temp) / name).read_bytes() != tracked.read_bytes():
                fail(f"{tracked.relative_to(ROOT)} does not match a fresh regeneration")
    return len(GENERATED_TABLES)


def validate_n372_catalogue() -> int:
    base = ROOT / "codes/css/binomial_n372"
    with (base / "catalogue.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    destinations = set()
    for row in rows:
        path = contained_file(base, row["destination"])
        if path in destinations:
            fail("duplicate n372 catalogue destination")
        destinations.add(path)
        record = json.loads(path.read_text())
        expected = {key: str(record[key]) for key in ("n", "k", "family", "terms_per_cell", "girth", "row_weight", "column_weight")}
        expected.update(distance=str(record["distance"]["value"]),
                        J=str(len(record["e_terms"])), L=str(len(record["e_terms"][0])), P=str(math.prod(record["group"])),
                        group=" x ".join(f"Z_{modulus}" for modulus in record["group"]),
                        all_ones_in_rowspace=str(record["all_ones_in_rowspace_hx"]).lower())
        if record["all_ones_in_rowspace_hx"] != record["all_ones_in_rowspace_hz"] or any(row[key] != value for key, value in expected.items()):
            fail(f"n372 catalogue/JSON mismatch: {row['destination']}")
    if len(rows) != 2 or destinations != {p.resolve() for p in (base / "instances").glob("*.json")}:
        fail("n372 catalogue instance inventory mismatch (expected 2)")
    essential = destinations | { (base / name).resolve() for name in ("catalogue.csv", "validate_instances.py", "README.md") }
    if not essential <= checksum_inventory(base / "SHA256SUMS"):
        fail("n372 checksum inventory omits essential files")
    return len(rows)


def validate_family_check_weights() -> int:
    """Rows of code_families.csv that name a plain-fold definition must carry its max_check_weight.

    A folded check's Pauli weight is the parent row weight minus its Y count.
    """
    with (ROOT / "data/comparison/code_families.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    checked = 0
    for row in rows:
        match = re.search(r"plain-involution catalogue (\S+)", row["note"])
        if not match:
            continue
        paths = list((ROOT / "codes/plain_fold").glob(f"*/instances/{match[1]}.json"))
        if len(paths) != 1:
            fail(f"code_families.csv row {row['name']} names {match[1]}, which has {len(paths)} definitions")
        weight = json.loads(paths[0].read_text())["max_check_weight"]
        if row["check_weight"] != str(weight):
            fail(f"code_families.csv row {row['name']}: check_weight {row['check_weight']} != {weight}")
        checked += 1
    return checked


def validate_family_bounds() -> int:
    """d_bound in code_families.csv must match the bracket: exact needs d_lo = d_hi, range needs
    d_lo < d_hi, and upper needs no d_lo or one below d_hi."""
    with (ROOT / "data/comparison/code_families.csv").open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        lo, hi, bound = row["d_lo"], row["d_hi"], row["d_bound"]
        ok = {
            "exact": lo != "" and hi != "" and int(lo) == int(hi),
            "range": lo != "" and hi != "" and int(lo) < int(hi),
            "upper": hi != "" and (lo == "" or int(lo) < int(hi)),
        }.get(bound, False)
        if not ok:
            fail(f"code_families.csv row {row['name']}: d_bound {bound!r} does not fit d_lo {lo!r}, d_hi {hi!r}")
    return len(rows)


def validate_data_files() -> tuple[int, int]:
    json_count = 0
    npz_count = 0
    for path in (p for p in repository_files() if p.suffix == ".json"):
        json.loads(path.read_text())
        json_count += 1
    for path in (p for p in repository_files() if p.suffix == ".npz"):
        if not zipfile.is_zipfile(path):
            fail(f"invalid NPZ archive: {path.relative_to(ROOT)}")
        with zipfile.ZipFile(path) as archive:
            bad = archive.testzip()
            if bad:
                fail(f"corrupt NPZ member {bad}: {path.relative_to(ROOT)}")
        npz_count += 1
    return json_count, npz_count


def validate_decoding_inputs() -> int:
    base = ROOT / "decoding/code_capacity/inputs"
    rows = list(csv.DictReader((base / "catalog.csv").open(newline="")))
    sources = [*(base / "cpm").glob("*.cpm"), *(ROOT / "codes/css/cpm_pp/instances").glob("*.cpm")]
    definitions = {hashlib.sha256(path.read_bytes()).hexdigest() for path in sources}
    for row in rows:
        npz = contained_file(base, row["npz"])
        npz_hash = hashlib.sha256(npz.read_bytes()).hexdigest()
        if npz_hash != row["npz_sha256"]:
            fail(f"decoding NPZ hash mismatch: {npz.relative_to(ROOT)}")
        if row["cpm_sha256"] not in definitions:
            fail(f"decoding input {row['npz']} has no CPM definition with hash {row['cpm_sha256']}")
    return len(rows)


def main() -> int:
    shared_files = validate_shared_files()
    catalogue_rows = validate_cpm_catalogue()
    checksum_rows = validate_sha256s()
    main_checksum_rows = sum(p.suffix == ".cpm" for p in checksum_inventory(ROOT / "codes/css/cpm_pp/SHA256SUMS"))
    if catalogue_rows != main_checksum_rows:
        fail(f"catalogue/checksum count mismatch: {catalogue_rows} != {main_checksum_rows}")
    generated_tables = validate_generated_tables()
    n372_codes = validate_n372_catalogue()
    family_weights = validate_family_check_weights()
    family_bounds = validate_family_bounds()
    interval_witnesses = check_count("exact interval witnesses", validate_exact_interval_witnesses())
    supplement_logicals = check_count("supplement logical records", validate_supplement_logicals())
    permanent_records = check_count("permanent-vector records", validate_permanent_vectors())
    construction_witnesses = check_count("construction witnesses", validate_construction_witnesses())
    supplement_evidence = check_count("supplement records linked to evidence", validate_supplement_evidence())
    for script in ("scripts/validate_plain_fold_j4l10_parents.py", "codes/css/binomial_n372/validate_instances.py", "codes/group_algebra/zsz_lp_fold/verify.py"):
        subprocess.run([sys.executable, str(ROOT / script)], cwd=ROOT, check=True)
    json_count, npz_count = validate_data_files()
    decoding_inputs = validate_decoding_inputs()
    plain_codes = validate_plain_catalogue()
    reverse_parents = validate_reverse_parents()
    reverse = validate_reverse_folds()
    print(
        "OK: "
        f"{shared_files} tracked files, {catalogue_rows} CPM files, {checksum_rows} checksums, "
        f"{generated_tables} regenerated tables, "
        f"{n372_codes} binomial n372 codes, {family_weights} family check weights, {family_bounds} family bounds, {interval_witnesses} exact interval witness, {supplement_logicals} supplement logical record, {permanent_records} permanent-vector records, {construction_witnesses} construction witnesses, {supplement_evidence} supplement records linked to evidence, {json_count} JSON files, "
        f"{npz_count} NPZ files, {decoding_inputs} decoding inputs, "
        f"{plain_codes} plain-fold realizations, "
        f"{reverse_parents} reverse-foldable J4L10 parents, {reverse['folds']} reversing folds in "
        f"{reverse['families']} families with {reverse['witnesses']} fold logicals"
    )
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, json.JSONDecodeError, zipfile.BadZipFile, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
