"""Tests for the matched-(J, L) comparison figure."""
import unittest

import halved_table as ht
import plot_halved_vs_css_matched as m


class PlottedCellTests(unittest.TestCase):
    def test_the_code_behind_the_certified_readout_is_drawn(self):
        """A cell kept only by the certified staircase is drawn.

        The fixture has n=260 (floor 18, ceiling 20) after n=200 (floor 16, ceiling 20).
        """
        from test_halved_table import row, write_table
        rows = [row("fold_j4l10_P40", 200, 43, 16, 20, "bracketed"),
                row("fold_j4l10_P52", 260, 55, 18, 20, "bracketed")]
        drawn, extra = m.plotted_cells(ht._rows(write_table(rows)))
        self.assertIn(260, {r["n"] for r in drawn} | {r["n"] for r in extra})

    def test_every_certified_readout_is_drawn_in_its_panel(self):
        """Each panel draws the code quoted by its certified readout.

        The witness readout runs over every cell, including withheld cells,
        and is not checked here.  In (4,10) it quotes n=235, an unmeasured
        cell that withhold_unproved drops.
        """
        css, fold = m.load_css(), ht.by_family()
        for key in [k for row in m.GRID for k in row]:
            summary = m.readout(key, css.get(key, []), fold[key])
            if summary is None:
                continue
            drawn, extra = m.plotted_cells(fold[key])
            shown = {r["n"] for r in drawn} | {r["n"] for r in extra}
            self.assertIn(summary["n_fold"], shown, f"{key}: certified readout")


class ReadoutGuardTests(unittest.TestCase):
    """Inputs for which readout returns None."""

    def cell(self, n, k, lo, hi):
        return {"family": "j4l10", "J": 4, "L": 10, "P": n // 10, "n": n, "k": k,
                "ub": hi, "lb": lo, "st": "bracketed" if lo else "unmeasured",
                "exact": False, "name": f"fold_j4l10_P{n // 10}"}

    def test_a_family_with_no_proved_floor_reports_nothing(self):
        got = m.readout((4, 16), [{"n": 100, "d": 8}], [self.cell(200, 40, None, 12)])
        self.assertIsNone(got)

    def test_a_css_frontier_above_every_proved_floor_reports_nothing(self):
        """No distance is attained by both sides."""
        got = m.readout((4, 10), [{"n": 100, "d": 30}], [self.cell(200, 40, 18, 20)])
        self.assertIsNone(got)


if __name__ == "__main__":
    unittest.main()
