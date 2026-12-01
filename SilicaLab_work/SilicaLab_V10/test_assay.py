import unittest
import numpy as np
from assay import forward, fit_trace, fit, fit_calibration, read_traces

class AssayTests(unittest.TestCase):
    def test_mass_and_time_zero(self):
        d=forward(dict(baseline=.03,intercept=.01))
        self.assertAlmostEqual(d['rows'][0]['absorbance'],.04)
        self.assertAlmostEqual(d['eventual_reactive_mg_L']+d['assigned_nonreactive_mg_L'],d['total_mg_L'])
        self.assertTrue(all(0<=r['expected_mg_L']<=200 for r in d['rows']))
        self.assertEqual([r['assay_time_min'] for r in d['endpoints']],[1,5,10,15,20,30])
    def test_reject_invalid(self):
        for p in (dict(total=300),dict(dilution=0),dict(k_slow=-1),dict(interval=0),dict(fast=float('nan')),dict(slope=0)):
            with self.assertRaises(ValueError):forward(p)
    def test_zero_reactive(self):
        d=forward(dict(fast=0,slow=0,total=50,nonreactive=50,baseline=.02))
        self.assertTrue(all(r['absorbance']==.02 for r in d['rows']))
    def test_dilution_and_units(self):
        a=forward(dict(dilution=1));b=forward(dict(dilution=10))
        self.assertAlmostEqual(a['rows'][-1]['absorbance'],10*b['rows'][-1]['absorbance'])
        self.assertAlmostEqual(a['rows'][-1]['expected_mg_L'],b['rows'][-1]['expected_mg_L'])
    def test_fixed_recovery_across_intervals(self):
        for interval in (.1,.5,2):
            p=dict(baseline=.035,interval=interval,noise_sd=0)
            f=fit_trace(p,forward(p)['rows'])
            self.assertAlmostEqual(f['baseline_absorbance'],.035,places=5)
            for c in f['components']: self.assertAlmostEqual(c['concentration_mg_L'],100,places=3)
            self.assertIsNone(f['total_minus_eventual_mg_L'])
    def test_variable_recovery(self):
        p=dict(baseline=.02,k_fast=.7,k_slow=.05,duration=60,interval=.5)
        f=fit_trace(dict(mode='variable'),forward(p)['rows'])
        self.assertLess(f['rmse'],1e-6)
        self.assertAlmostEqual(f['components'][0]['rate_min_inverse'],.7,places=3)
        self.assertAlmostEqual(f['components'][1]['rate_min_inverse'],.05,places=3)
    def test_noise_uncertainty(self):
        p=dict(noise_sd=.001,baseline=.03)
        f=fit_trace(p,forward(p)['rows'])
        self.assertLess(f['rmse'],.002)
        for c in f['components']:
            self.assertLess(abs(c['concentration_mg_L']-100),5)
            self.assertGreater(c['concentration_se'],0)
    def test_total_cap(self):
        f=fit_trace(dict(total_recoverable_mg_L=180),forward({})['rows'])
        self.assertLessEqual(f['eventual_reactive_mg_L'],180.00001)
        self.assertTrue(any('Constraint active' in x for x in f['warnings']))
        self.assertTrue(all(c['concentration_ci95'] is None for c in f['components']))
    def test_unidentifiable_rates(self):
        p=dict(k_fast=.03,k_slow=.03)
        f=fit_trace(p,forward(p)['rows'])
        self.assertFalse(f['identifiable'])
        self.assertTrue(all(c['concentration_se'] is None for c in f['components']))
    def test_one_component(self):
        p=dict(fast=200,slow=0,total=250)
        f=fit_trace(dict(components=1),forward(p)['rows'])
        self.assertAlmostEqual(f['eventual_reactive_mg_L'],200,places=3)
    def test_same_endpoint(self):
        slow=150;fast=100+(100-slow)*(-np.expm1(-.03*15))/(-np.expm1(-.42*15))
        a=forward({});b=forward(dict(fast=fast,slow=slow,nonreactive=250-fast-slow))
        self.assertAlmostEqual(a['endpoints'][3]['detected_mg_L'],b['endpoints'][3]['detected_mg_L'])
        self.assertGreater(abs(a['endpoints'][0]['detected_mg_L']-b['endpoints'][0]['detected_mg_L']),1)
    def test_replicates_metadata_and_total(self):
        d=forward({});text='assay_time_min,absorbance,sample_id,replicate,sample_age_h,total_recoverable_mg_L\n'
        for rep in (1,2):
            text+=''.join(f"{r['assay_time_min']},{r['absorbance']},SYNTHETIC,{rep},24,250\n" for r in d['rows'])
        f=fit(dict(csv=text));self.assertEqual(f['replicates'][0]['n'],2)
        self.assertAlmostEqual(f['traces'][0]['total_minus_eventual_mg_L'],50,places=3)
        self.assertEqual(f['traces'][0]['rows'][0]['sample_age_h'],'24')
    def test_reject_mixed_ages(self):
        with self.assertRaises(ValueError):read_traces('assay_time_min,absorbance,sample_age_h\n'+''.join(f'{i},{i*.1},{i}\n' for i in range(6)))
    def test_calibration(self):
        f=fit_calibration(dict(csv='standard_mg_L,absorbance\n0,.01\n5,.11\n10,.21\n20,.41'))
        self.assertAlmostEqual(f['slope'],.02);self.assertAlmostEqual(f['intercept'],.01)
if __name__=='__main__':unittest.main()
