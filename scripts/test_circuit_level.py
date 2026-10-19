"""Checks of the circuit-level result summaries and the fold95 figure loader."""
import json
import unittest

import gen_fold95_ler as g

SNAPSHOT = g.CIRCUIT_LEVEL
FIELDS = {'p', 'shots', 'failures', 'P_L', 'eps_per_logical_round', 'by_basis'}


class SummaryTests(unittest.TestCase):
    def summary(self, name):
        return json.loads((SNAPSHOT / name).read_text())

    def test_fold95_results(self):
        doc = self.summary('fold95.json')
        self.assertEqual((doc['k'], doc['rounds']), (22, 20))
        got = [(r['p'], r['shots'], r['failures']) for r in doc['results']]
        self.assertEqual(got, [(0.001, 372967424, 10), (0.002, 8388608, 152), (0.003, 262144, 426),
                               (0.004, 4096, 162), (0.005, 1024, 273)])

    def test_fold186_result(self):
        doc = self.summary('fold186.json')
        (r,) = doc['results']
        self.assertEqual((doc['k'], doc['rounds'], r['p'], r['shots'], r['failures']),
                         (65, 20, 0.001, 557503376, 0))
        self.assertEqual(r['P_L_upper_95'], 3 / r['shots'])

    def test_rows_hold_final_results_only(self):
        for name in ('fold95.json', 'fold186.json', 'surface_d11.json'):
            for r in self.summary(name)['results']:
                self.assertLessEqual(set(r) - {'P_L_upper_95', 'eps_per_logical_round_upper_95',
                                               'eps_per_round_upper_95'}, FIELDS, name)
                self.assertEqual(sum(b['shots'] for b in r['by_basis'].values()), r['shots'])
                self.assertEqual(sum(b['failures'] for b in r['by_basis'].values()), r['failures'])

    def test_rates_follow_from_the_counts(self):
        for name in ('fold95.json', 'surface_d11.json'):
            doc = self.summary(name)
            for r in doc['results']:
                self.assertEqual(r['P_L'], r['failures'] / r['shots'])
                self.assertAlmostEqual(r['eps_per_logical_round'],
                                       1 - (1 - r['P_L']) ** (1 / (doc['k'] * doc['rounds'])))

    def test_surface_results(self):
        doc = self.summary('surface_d11.json')
        self.assertEqual((doc['k'], doc['rounds']), (1, 20))
        got = [(r['p'], r['shots'], r['failures']) for r in doc['results']]
        self.assertEqual(got, [(0.001, 340884000, 38), (0.002, 10313500, 34), (0.003, 1510500, 65),
                               (0.004, 386000, 91), (0.005, 213000, 189)])

    def test_figure_reads_every_surface_result(self):
        rows = g.load_surface(g.SURFACE)
        self.assertEqual([(p, f, n) for p, _, f, n in rows],
                         [(r['p'], r['failures'], r['shots']) for r in self.summary('surface_d11.json')['results']])

    def test_manuscript_rows_follow_from_the_summaries(self):
        import csv
        rows = {int(r['n']): r for r in csv.DictReader((SNAPSHOT / 'manuscript.csv').open())}
        fold95 = self.summary('fold95.json')
        r95 = next(r for r in fold95['results'] if r['p'] == 0.001)
        row = rows[95]
        self.assertEqual((int(row['k']), int(row['rounds']), int(row['shots']), int(row['failures'])),
                         (fold95['k'], fold95['rounds'], r95['shots'], r95['failures']))
        self.assertAlmostEqual(float(row['block_logical_error_rate'].split()[0]), r95['P_L'], delta=0.05 * r95['P_L'])
        self.assertAlmostEqual(float(row['per_logical_qubit_per_round_rate']), r95['eps_per_logical_round'],
                               delta=0.05 * r95['eps_per_logical_round'])
        fold186 = self.summary('fold186.json')
        (r186,) = fold186['results']
        row = rows[186]
        self.assertEqual((int(row['k']), int(row['shots']), int(row['failures'])), (fold186['k'], r186['shots'], 0))
        self.assertAlmostEqual(float(row['block_logical_error_rate'].lstrip('<')), r186['P_L_upper_95'],
                               delta=0.05 * r186['P_L_upper_95'])

    def test_folder_holds_summaries_only(self):
        self.assertEqual(sorted(p.name for p in SNAPSHOT.iterdir()),
                         ['README.md', 'SHA256SUMS', 'fold186.json', 'fold95.json', 'manuscript.csv', 'surface_d11.json'])

    def test_figure_reads_every_fold95_result(self):
        rows = g.load(g.DATA)
        self.assertEqual([(p, f, n) for p, _, f, n in rows],
                         [(r['p'], r['failures'], r['shots']) for r in self.summary('fold95.json')['results']])


if __name__ == '__main__':
    unittest.main()
