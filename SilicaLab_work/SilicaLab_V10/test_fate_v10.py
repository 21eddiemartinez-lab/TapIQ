"""V0.10 tests: units, silica-fate mass accounting, assay bounds, comparison, identifiability, HTTP."""
import json
import math
import threading
import unittest
import urllib.error
import urllib.request
from http.server import HTTPServer

import numpy as np

import assay
import fate
from units import to_sio2, from_sio2, MW_SI, MW_SIO2
from lab import Handler


class Units(unittest.TestCase):
    def test_si_sio2_factor(self):
        self.assertAlmostEqual(to_sio2(1, 'mg/L Si'), 60.0843 / 28.0855, places=12)
        self.assertAlmostEqual(to_sio2(1, 'mg/L Si'), 2.1393, places=4)
        self.assertAlmostEqual(to_sio2(1, 'mmol/L'), 60.0843)
        self.assertAlmostEqual(MW_SIO2 - MW_SI, 2 * 15.9994, places=3)

    def test_round_trip_and_rejects(self):
        for u in ('mg/L SiO2', 'mg/L Si', 'mmol/L'):
            self.assertAlmostEqual(from_sio2(to_sio2(123.4, u), u), 123.4)
        with self.assertRaises(ValueError): to_sio2(1, 'ppm')
        with self.assertRaises(ValueError): to_sio2(float('nan'), 'mg/L SiO2')


def balance(d):
    for r in d['rows']:
        yield r['total_mg_L'] - r['reactive_mg_L'] - r['converted_mg_L'] - r['preexisting_nonreactive_mg_L']


class FatePrediction(unittest.TestCase):
    CASES = [dict(total=350, hours=48), dict(total=250, hours=24), dict(total=600, ph=8, temp=40, hours=12),
             dict(total=80, unit='mg/L Si', initial_reactive=70, hours=100), dict(total=5, unit='mmol/L', hours=72)]

    def test_mass_balance_nonnegativity_monotonic(self):
        for c in self.CASES:
            d = fate.predict(c)
            self.assertLess(max(abs(x) for x in balance(d)), 1e-9, c)
            rows = d['rows']
            self.assertEqual(rows[0]['aging_time_h'], 0)
            self.assertEqual(rows[0]['converted_mg_L'], 0)
            r = np.array([x['reactive_mg_L'] for x in rows])
            self.assertTrue(np.all(r >= 0) and np.all(np.diff(r) <= 1e-9), c)
            self.assertTrue(all(x['converted_mg_L'] >= -1e-12 for x in rows))
            self.assertTrue(all(x['reactive_low_mg_L'] - 1e-9 <= x['reactive_mg_L'] <= x['reactive_high_mg_L'] + 1e-9 for x in rows))
            # reactive never falls below the amorphous-silica solubility used by the model
            self.assertTrue(np.all(r >= min(r[0], rows[0]['solubility_mg_L']) - 1e-6))

    def test_regression_matches_preserved_reference(self):
        # Same physics as V0.8/V0.9: 350 mg/L SiO2, pH 7, 25 C, I 0.1, 48 h -> ~205.35 mg/L
        d = fate.predict(dict(total=350, hours=48))
        self.assertAlmostEqual(d['rows'][-1]['reactive_mg_L'], 205.35, delta=.01)

    def test_si_input_equals_sio2_input(self):
        a = fate.predict(dict(total=100, unit='mg/L Si', hours=48))
        b = fate.predict(dict(total=100 * MW_SIO2 / MW_SI, unit='mg/L SiO2', hours=48))
        self.assertAlmostEqual(a['start']['total'], b['start']['total'])
        for x, y in zip(a['rows'], b['rows']):
            self.assertAlmostEqual(x['reactive_mg_L'], y['reactive_mg_L'], places=6)
        self.assertAlmostEqual(a['factor_from_sio2'], MW_SI / MW_SIO2)
        self.assertIn('mg/L as Si', a['headline'])

    def test_undersaturated_stays_dissolved(self):
        d = fate.predict(dict(total=80, hours=720))
        self.assertTrue(all(r['converted_mg_L'] == 0 for r in d['rows']))
        self.assertIn('Below amorphous-silica solubility', d['headline'])

    def test_preexisting_nonreactive_is_carried(self):
        d = fate.predict(dict(total=400, initial_reactive=300, hours=24))
        self.assertTrue(all(abs(r['preexisting_nonreactive_mg_L'] - 100) < 1e-9 for r in d['rows']))
        self.assertTrue(any('Pre-existing' in w for w in d['warnings']))
        assumed = fate.predict(dict(total=400, hours=24))
        self.assertTrue(assumed['start']['reactive_assumed'])

    def test_support_flags(self):
        low = {c['check']: c['within'] for c in fate.predict(dict(total=250, hours=24))['checks']}
        self.assertFalse(low['Starting reactive silica inside benchmark concentration range'])
        mid = {c['check']: c['within'] for c in fate.predict(dict(total=450, hours=24))['checks']}
        self.assertTrue(mid['Starting reactive silica inside benchmark concentration range'])
        far = fate.predict(dict(total=450, temp=10, hours=24))
        self.assertFalse({c['check']: c['within'] for c in far['checks']}['Temperature inside published data range'])

    def test_oligomer_snapshot_only_at_25C(self):
        self.assertIsNotNone(fate.predict(dict(total=300, hours=1))['oligomer_equilibrium_snapshot'])
        self.assertIsNone(fate.predict(dict(total=300, temp=30, hours=1))['oligomer_equilibrium_snapshot'])

    def test_input_errors_are_readable(self):
        cases = [(dict(hours=1), 'Starting total silica is required'),
                 (dict(total='abc'), 'must be a number'),
                 (dict(total=100, initial_reactive=150), 'cannot be larger'),
                 (dict(total=100, ph=12), 'pH must be between'),
                 (dict(total=0), 'greater than zero'),
                 (dict(total=100, unit='ppm'), 'Unknown silica unit')]
        for p, msg in cases:
            with self.assertRaises(ValueError) as e: fate.predict(p)
            self.assertIn(msg, str(e.exception))


class FateAssay(unittest.TestCase):
    def test_bounds_and_mass(self):
        d = fate.assay_view(dict(total=400, initial_reactive=380, hours=24, k_reactive=.42, k_other=.03))
        other = d['converted_mg_L'] + d['preexisting_nonreactive_mg_L']
        self.assertAlmostEqual(d['reactive_mg_L'] + other, 400)
        self.assertGreater(d['converted_mg_L'], 0)
        for r in d['rows']:
            self.assertLessEqual(r['lower_bound_mg_L'], r['assumed_scenario_mg_L'] + 1e-12)
            self.assertLessEqual(r['assumed_scenario_mg_L'], r['upper_bound_mg_L'] + 1e-12)
            self.assertAlmostEqual(r['upper_bound_mg_L'] - r['lower_bound_mg_L'], other)
            self.assertLessEqual(r['upper_bound_mg_L'], 400 + 1e-9)
        self.assertEqual(d['rows'][0]['lower_bound_mg_L'], 0)
        self.assertAlmostEqual(d['rows'][-1]['lower_bound_mg_L'], d['reactive_mg_L'] * (1 - math.exp(-.42 * 30)))
        self.assertEqual([e['assay_time_min'] for e in d['endpoints']], [1, 2, 5, 10, 15, 20, 30])

    def test_matches_fate_prediction_and_requires_rate(self):
        p = dict(total=350, hours=48)
        end = fate.predict(p)['rows'][-1]['reactive_mg_L']
        self.assertAlmostEqual(fate.assay_view({**p, 'k_reactive': 1})['reactive_mg_L'], end, places=6)
        with self.assertRaises(ValueError): fate.assay_view(p)
        with self.assertRaises(ValueError): fate.assay_view({**p, 'k_reactive': 1, 'aging_time_h': 49})
        self.assertEqual(fate.assay_view({**p, 'k_reactive': 1, 'aging_time_h': 0})['converted_mg_L'], 0)
        self.assertNotIn('assumed_scenario_mg_L', fate.assay_view({**p, 'k_reactive': 1})['rows'][0])


class FateCompare(unittest.TestCase):
    def test_model_generated_data_has_zero_residual(self):
        p = dict(total=400, hours=48)
        rows = fate.predict(p)['rows']
        pick = [r for r in rows if r['checkpoint']]
        text = 'aging_time_h,measured_reactive\n' + ''.join(f"{r['aging_time_h']!r},{r['reactive_mg_L']!r}\n" for r in pick)
        d = fate.compare({**p, 'csv': text})
        self.assertLess(d['rmse_mg_L'], 1e-6)
        self.assertEqual(d['fraction_within_seed_range'], 1)

    def test_units_replicates_and_errors(self):
        p = dict(total=400, hours=48)
        si = 400 / (MW_SIO2 / MW_SI)
        d = fate.compare({**p, 'measured_unit': 'mg/L Si', 'csv': f'aging_time_h,measured_reactive\n0,{si}\n0,{si}\n24,{si}\n'})
        self.assertAlmostEqual(d['rows'][0]['measured_mg_L'], 400)
        self.assertEqual(d['n'], 3)
        with self.assertRaises(ValueError) as e:
            fate.compare({**p, 'csv': 'aging_time_h,measured_reactive\n0,400\n4,abc\n'})
        self.assertIn('Row 3', str(e.exception))
        with self.assertRaises(ValueError): fate.compare({**p, 'csv': 'time_h,reactive_mg_L\n0,1\n1,1\n'})


class AssayAdditions(unittest.TestCase):
    def trace(self, noise):
        a = assay.forward(dict(noise_sd=noise))
        return 'assay_time_min,absorbance\n' + ''.join(f"{r['assay_time_min']},{r['absorbance']}\n" for r in a['rows'])

    def test_equivalent_fits_contain_truth_and_show_ambiguity(self):
        e = assay.equivalent_fits(dict(csv=self.trace(.002)))
        g = e['ranges']
        self.assertLessEqual(g['k_slow'][0], .03); self.assertGreaterEqual(g['k_slow'][1], .03)
        self.assertLessEqual(g['slow_mg_L'][0], 100); self.assertGreaterEqual(g['slow_mg_L'][1], 100)
        # With 0.002 A noise the slow amount is not pinned down to better than tens of mg/L.
        self.assertGreater(g['slow_mg_L'][1] - g['slow_mg_L'][0], 20)
        self.assertLess(e['second_component_p_value'], 1e-6)
        for r in e['points']: self.assertLessEqual(r['rmse'], e['threshold_rmse'] + 1e-12)

    def test_calibration_si_units(self):
        text = 'standard_mg_L,absorbance\n0,0\n5,0.1\n10,0.2\n'
        a = assay.fit_calibration(dict(csv=text))
        b = assay.fit_calibration(dict(csv=text, standard_unit='mg/L Si'))
        self.assertAlmostEqual(b['slope'] * MW_SIO2 / MW_SI, a['slope'])
        with self.assertRaises(ValueError) as e: assay.fit_calibration(dict(csv='standard_mg_L,absorbance\n0,0\nx,1\n5,1\n'))
        self.assertIn('row 3', str(e.exception))

    def test_trace_csv_row_error(self):
        with self.assertRaises(ValueError) as e:
            assay.read_traces('assay_time_min,absorbance\n0,0\n1,0.1\n2,bad\n3,.2\n4,.3\n5,.4\n')
        self.assertIn('row 4', str(e.exception))


class HttpV10(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = HTTPServer(('127.0.0.1', 0), Handler)
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True); cls.thread.start()
        cls.url = f'http://127.0.0.1:{cls.server.server_port}'

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown(); cls.server.server_close(); cls.thread.join()

    def post(self, path, data, raw=None):
        req = urllib.request.Request(self.url + path, data=raw if raw is not None else json.dumps(data).encode(),
                                     headers={'Content-Type': 'application/json'})
        with urllib.request.urlopen(req, timeout=30) as r: return json.loads(r.read())

    def test_endpoints(self):
        d = self.post('/api/fate', dict(total=250, unit='mg/L SiO2', ph=7, temp=25, ionic=.1, hours=24))
        self.assertEqual(d['rows'][0]['total_mg_L'], 250)
        a = self.post('/api/fate/assay', dict(total=250, hours=24, k_reactive=.42))
        self.assertIn('upper_bound_mg_L', a['rows'][0])
        c = self.post('/api/fate/compare', dict(total=250, hours=24, csv='aging_time_h,measured_reactive\n0,250\n24,245\n'))
        self.assertEqual(c['n'], 2)
        e = self.post('/api/assay/equivalent', dict(csv=AssayAdditions.trace(None, .002)))
        self.assertGreater(e['equivalent_count'], 0)
        page = urllib.request.urlopen(self.url + '/?x=1', timeout=10).read()
        self.assertIn(b'Define my starting water', page)

    def test_errors_are_400_with_message(self):
        for data, raw, msg in ((dict(), None, 'Starting total silica is required'), (None, b'{not json', 'not valid JSON'),
                               (dict(total=100, initial_reactive=200), None, 'cannot be larger')):
            with self.assertRaises(urllib.error.HTTPError) as e: self.post('/api/fate', data, raw)
            self.assertEqual(e.exception.code, 400)
            self.assertIn(msg, json.loads(e.exception.read())['error'])


if __name__ == '__main__':
    unittest.main()
