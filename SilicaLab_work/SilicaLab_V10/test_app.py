import unittest
import numpy as np
from lab import simulation,sweep,fit,read_csv
from silica_model import Water
from kinetics import simulate
P=dict(feed=40,recovery=85,ph=7,temp=25,ionic=.1,cp=1,hours=48,seed=.1,mult=1)
class AppTests(unittest.TestCase):
    def test_sim(self):
        a=simulation(P);r=a['rows']; self.assertAlmostEqual(r[0]['reactive_mg_L'],40/.15);self.assertEqual(len(r),241);self.assertTrue(all(abs(x['reactive_mg_L']+x['transformed_mg_L']-r[0]['reactive_mg_L'])<1e-6 for x in r));self.assertTrue(all(x['reactive_mg_L']>=y['reactive_mg_L']-1e-6 for x,y in zip(r,r[1:])))
    def test_below_equilibrium(self):
        a=simulation({**P,'recovery':0});self.assertEqual(a['rows'][-1]['reactive_mg_L'],40);self.assertIsNone(a['t10'])
    def test_sweep(self):
        a=sweep({**P,'axis':'recovery','lo':60,'hi':90});self.assertEqual(len(a['rows']),25);self.assertAlmostEqual(a['rows'][-1]['initial_mg_L'],400)
    def test_fit(self):
        w=Water(feed=400,recovery=0,ph=7,temp=25,ionic=.1);r=simulate(w,[0,1,4,8,24,48],.1,.4);data='time_h,reactive_mg_L\n'+'\n'.join(f"{x['time_h']},{x['reactive_mg_L']}" for x in r);a=fit({**P,'csv':data});self.assertAlmostEqual(a['mult'],.4,places=4);self.assertLess(a['fit_rmse'],.01)
    def test_invalid(self):
        with self.assertRaises(ValueError):simulation({**P,'recovery':100})
    def test_bench(self):self.assertEqual(len(read_csv('benchmark_summary.csv')),8);self.assertEqual(len(read_csv('dataset_inventory.csv')),61)
if __name__=='__main__':unittest.main()
