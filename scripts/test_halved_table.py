#!/usr/bin/env python3
"""Tests for the halved-frontier loader shared by Figs. 3 and 4.

The tests check assumptions about the contents of ``code_families.csv``.
"""
import csv
import tempfile
import unittest
import unittest.mock
from pathlib import Path

import halved_table as ht


def write_table(rows):
    """A minimal code_families.csv holding just the given halved rows."""
    fields = ["family", "name", "n", "k", "d_lo", "d_hi", "d_bound",
              "check_weight", "source", "arxiv", "table", "origin", "note"]
    tmp = Path(tempfile.mkdtemp()) / "code_families.csv"
    with tmp.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            base = {f: "" for f in fields}
            base.update(family=ht.FAMILY_LABEL, check_weight="8", source="this work",
                        origin="repo")
            base.update(r)
            w.writerow(base)
    return tmp


def row(name, n, k, lo, hi, tier):
    return {"name": name, "n": str(n), "k": str(k),
            "d_lo": "" if lo is None else str(lo), "d_hi": str(hi),
            "d_bound": "exact" if tier == "exact" else "upper",
            "note": f"symplectic halving of a pair-partition parent; {tier}"}


class LoaderTests(unittest.TestCase):
    def test_reads_the_repository_table(self):
        cells = ht.cells()
        self.assertTrue(cells)
        for r in cells:
            self.assertIn(r["st"], ht.TIERS)
            self.assertEqual(r["exact"], ht.TIERS[r["st"]])
            self.assertGreater(r["ub"], 0)

    def test_loose_4_12_rows_are_recorded_but_not_drawn(self):
        """P61 and P83 (witness ceilings 8 and 7 above their proved floors) are recorded and not drawn."""
        with ht.FAMILIES.open(newline="") as fh:
            names = {r["name"] for r in csv.DictReader(fh)}
        self.assertLessEqual({"fold_j4l12_P61", "fold_j4l12_P83"}, names)
        self.assertEqual(ht.UNPLOTTED, {"fold_j4l12_P61", "fold_j4l12_P83"})
        drawn = {(r["family"], r["n"]) for r in ht.cells()}
        self.assertNotIn(("j4l12", 366), drawn)
        self.assertNotIn(("j4l12", 498), drawn)

    def test_one_point_per_blocklength_per_family(self):
        """Each family has at most one cell per blocklength."""
        seen = [(r["family"], r["n"]) for r in ht.cells()]
        self.assertEqual(len(seen), len(set(seen)))

    def test_representative_never_costs_a_proved_value(self):
        """The realization kept for each cell has the largest proved floor among its modal-k realizations."""
        chosen = {(r["family"], r["n"]): r for r in ht.cells()}
        best_lb = {}
        for r in ht._rows(ht.FAMILIES) + ht._readmitted():
            key = (r["family"], r["n"])
            if key in ht.EXCLUDE_CELLS or key not in chosen:
                continue
            if r["k"] != chosen[key]["k"]:
                continue        # off-modal k is dropped by the loader
            best_lb[key] = max(best_lb.get(key, 0), r["lb"] or 0)
        for key, r in chosen.items():
            self.assertGreaterEqual(
                r["lb"] or 0, best_lb[key],
                f"{key}: kept a realization proving {r['lb']} while another proves "
                f"{best_lb[key]}")

    def test_readmits_the_comparison_only_exclusions(self):
        """Cells excluded from the comparison table only are readmitted to Figs. 3 and 4.

        (4,16) n=448 is excluded from code_families.csv for the cross-family
        figures and is kept in halved_frontier.pdf.
        """
        got = {(r["family"], r["n"]) for r in ht.cells()}
        for key in ht.COMPARISON_ONLY_EXCLUSIONS:
            self.assertIn(key, got, f"{key} was excluded from the comparison only")
        readmitted = {(r["family"], r["n"]) for r in ht._readmitted()}
        self.assertEqual(readmitted, ht.COMPARISON_ONLY_EXCLUSIONS)

    def test_the_explicit_path_is_the_same_table_as_the_default(self):
        """``cells(FAMILIES)`` (Fig. 3) and ``cells()`` (Fig. 4) return the same rows."""
        self.assertEqual([r["name"] for r in ht.cells()],
                         [r["name"] for r in ht.cells(ht.FAMILIES)])

    def test_readmitted_cells_are_absent_from_the_comparison_table(self):
        """Readmitted cells are absent from code_families.csv, which feeds Figs. 6 and 7."""
        in_csv = {(r["family"], r["n"]) for r in ht._rows(ht.FAMILIES)}
        for key in ht.COMPARISON_ONLY_EXCLUSIONS:
            self.assertNotIn(key, in_csv, f"{key} leaked into code_families.csv")

    def test_picks_the_best_code_in_a_shared_cell(self):
        t = write_table([row("fold_j3l8_P20", 80, 22, 8, 8, "exact"),
                         row("fold_j3l8_P20__other", 80, 22, 9, 9, "exact")])
        self.assertEqual([r["ub"] for r in ht.cells(t)], [9])

    def test_drops_the_off_modal_k(self):
        t = write_table([row("fold_j3l8_P20", 80, 22, 8, 8, "exact"),
                         row("fold_j3l8_P20__b", 80, 22, 7, 7, "exact"),
                         row("fold_j3l8_P20__odd", 80, 23, 12, 12, "exact")])
        got = ht.cells(t)
        self.assertEqual([(r["k"], r["ub"]) for r in got], [(22, 8)])

    def test_unmeasured_carries_no_floor(self):
        t = write_table([row("fold_j3l8_P20", 80, 22, None, 9, "unmeasured")])
        r, = ht.cells(t)
        self.assertIsNone(r["lb"])
        self.assertFalse(r["exact"])

    def test_rejects_a_tier_that_contradicts_its_bracket(self):
        bad = row("fold_j3l8_P20", 80, 22, 8, 9, "exact")
        bad["d_bound"] = "exact"
        with self.assertRaises(ValueError):
            ht.cells(write_table([bad]))

    def test_rejects_an_unknown_tier(self):
        bad = row("fold_j3l8_P20", 80, 22, 8, 9, "bracketed")
        bad["note"] = "symplectic halving of a pair-partition parent; probably fine"
        with self.assertRaises(ValueError):
            ht.cells(write_table([bad]))

    def test_rejects_a_tier_disagreeing_with_d_bound(self):
        bad = row("fold_j3l8_P20", 80, 22, 8, 8, "exact")
        bad["d_bound"] = "upper"
        with self.assertRaises(ValueError):
            ht.cells(write_table([bad]))

    def test_rejects_an_unparseable_name(self):
        bad = row("halved_j3l8_20", 80, 22, 8, 8, "exact")
        with self.assertRaises(ValueError):
            ht.cells(write_table([bad]))


class SelectionTests(unittest.TestCase):
    """The staircase and withholding rules that select the drawn cells."""

    @staticmethod
    def cell(n, ub, st="exact", lb=None):
        return {"family": "j4l10", "J": 4, "L": 10, "P": n // 5, "n": n, "k": n // 4,
                "ub": ub, "lb": ub if st == "exact" else lb, "st": st,
                "exact": st == "exact", "name": f"fold_j4l10_P{n // 5}"}

    def test_staircase_drops_a_dip(self):
        """A cell with a smaller upper bound than a shorter cell is dropped."""
        rows = [self.cell(100, 10), self.cell(150, 4), self.cell(200, 12)]
        self.assertEqual([r["n"] for r in ht.staircase(rows)], [100, 200])

    def test_staircase_is_monotone(self):
        rows = [self.cell(n, ub) for n, ub in
                [(60, 6), (90, 11), (110, 9), (140, 15), (150, 15), (200, 20)]]
        got = [r["ub"] for r in ht.staircase(rows)]
        self.assertEqual(got, sorted(set(got)))

    def test_staircase_takes_the_first_length_reaching_a_value(self):
        rows = [self.cell(140, 15), self.cell(150, 15)]
        self.assertEqual([r["n"] for r in ht.staircase(rows)], [140])

    def test_withholds_unmeasured_past_a_proved_cell(self):
        rows = [self.cell(100, 10), self.cell(200, 20, "unmeasured")]
        self.assertEqual([r["n"] for r in ht.withhold_unproved(rows)], [100])

    def test_keeps_unmeasured_before_any_proved_cell(self):
        rows = [self.cell(100, 10, "unmeasured"), self.cell(200, 20)]
        self.assertEqual([r["n"] for r in ht.withhold_unproved(rows)], [100, 200])

    def test_keeps_everything_when_nothing_is_proved(self):
        """With no exact cell in the family, as in (4,16), no cell is withheld."""
        rows = [self.cell(n, d, "bracketed", d - 1) for n, d in [(288, 13), (336, 15)]]
        rows.append(self.cell(360, 16, "unmeasured"))
        self.assertEqual(len(ht.withhold_unproved(rows)), 3)

    def test_bracketed_is_never_withheld(self):
        """A bracketed cell past an exact cell is kept."""
        rows = [self.cell(100, 10), self.cell(200, 20, "bracketed", 15)]
        self.assertEqual(len(ht.withhold_unproved(rows)), 2)

    def test_certified_staircase_keeps_a_cell_the_bound_staircase_drops(self):
        """The certified staircase keeps a best-floor cell that the bound staircase drops.

        The bound staircase advances on the upper bound.  The fixture has
        n=260 (floor 18, ceiling 20) after n=200 (floor 16, ceiling 20).
        """
        rows = [row("fold_j4l10_P40", 200, 43, 16, 20, "bracketed"),
                row("fold_j4l10_P52", 260, 55, 18, 20, "bracketed")]
        f = ht._rows(write_table(rows))
        bound = {r["n"] for r in ht.staircase(ht.withhold_unproved(f))}
        certified = {r["n"] for r in ht.certified_staircase(f)}
        self.assertIn(260, certified)
        self.assertNotIn(260, bound)

    def test_certified_staircase_is_monotone_in_the_proved_floor(self):
        rows = [row("fold_j4l10_P12", 60, 12, 6, 9, "bracketed"),
                row("fold_j4l10_P14", 70, 14, 4, 12, "bracketed"),
                row("fold_j4l10_P16", 80, 16, 8, 10, "bracketed"),
                row("fold_j4l10_P18", 90, 18, None, 20, "unmeasured")]
        got = ht.certified_staircase(ht._rows(write_table(rows)))
        self.assertEqual([(r["n"], r["lb"]) for r in got], [(60, 6), (80, 8)])

    def test_readmission_needs_only_the_spec_catalogue(self):
        """The readmitted (4,16) n=448 cell is read from codes/reverse_fold alone."""
        (got,) = ht._readmitted()
        self.assertEqual((got["family"], got["n"], got["k"], got["P"], got["ub"], got["lb"], got["st"]),
                         ("j4l16", 448, 227, 56, 18, 14, "bracketed"))

    def test_readmission_reads_the_spec_catalogue(self):
        """The readmitted cell's floor and status come from the codes/reverse_fold catalogues."""
        spec = next(e for e in ht.spec_entries() if (e["family"], e["n"]) == ("j4l16", 448))
        (got,) = ht._readmitted()
        self.assertEqual((got["k"], got["P"], got["ub"], got["lb"], got["st"]),
                         (spec["k"], spec["P"], spec["distance"]["upper_bound"],
                          spec["distance"]["lower_bound"], spec["distance"]["status"]))
        missing = ht.REPO_ROOT / "codes/reverse_fold/does_not_exist.json"
        with unittest.mock.patch.object(ht, "SPECS", missing):
            with self.assertRaisesRegex(FileNotFoundError, "required input"):
                ht._readmitted()

    def test_the_two_figures_select_the_same_cells(self):
        """Each family's drawn staircase is nonempty and strictly increasing in the upper bound."""
        for key, fam in ht.by_family().items():
            drawn = ht.staircase(ht.withhold_unproved(fam))
            self.assertTrue(drawn, key)
            ubs = [r["ub"] for r in drawn]
            self.assertEqual(ubs, sorted(set(ubs)), key)


if __name__ == "__main__":
    unittest.main(verbosity=2)
