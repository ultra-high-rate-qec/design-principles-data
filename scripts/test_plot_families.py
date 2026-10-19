"""Tests for the family-comparison figure script."""
import pathlib
import unittest

import plot_families


class OutputPathTests(unittest.TestCase):
    """Output file names for stems, including stems that contain a decimal point."""

    def paths(self, stem):
        return [p.name for p in plot_families.output_paths(pathlib.Path(stem))]

    def test_fractional_min_gain_stems_stay_distinct(self):
        """Stems for --min-gain 1.5, 1.05 and 1.25 give distinct output files."""
        stems = ["kd2n_vs_n_linear_n900_g1.5",
                 "kd2n_vs_n_linear_n900_g1.05",
                 "kd2n_vs_n_linear_n900_g1.25"]
        written = [name for stem in stems for name in self.paths(stem)]
        self.assertEqual(len(written), len(set(written)), written)
        self.assertIn("kd2n_vs_n_linear_n900_g1.5.pdf", written)

    def test_an_explicit_out_naming_a_pdf_is_not_doubled(self):
        self.assertEqual(self.paths("x.pdf"), ["x.pdf", "x.png"])

    def test_a_plain_stem_gains_both_extensions(self):
        self.assertEqual(self.paths("noncss_kd2n"), ["noncss_kd2n.pdf", "noncss_kd2n.png"])


class UnplottedRowTests(unittest.TestCase):
    def test_kd2n_figures_skip_the_rows_the_halved_figures_skip(self):
        import halved_table
        names = {r["name"] for r in plot_families.load("headline", False)}
        self.assertFalse(names & halved_table.UNPLOTTED)


if __name__ == "__main__":
    unittest.main()
