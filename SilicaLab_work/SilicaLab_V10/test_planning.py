import unittest, numpy as np
from lab import water,settings,simulation
from planning import maps,compare
from test_app import P
class PlanningTests(unittest.TestCase):
    def test_maps(self):
        for mode,b in [('ph',(150,400,5,9)),('temp',(150,400,23,40)),('recovery',(20,60,60,90))]:
            q={**P,'map':mode,'n':9,**dict(zip(('xlo','xhi','ylo','yhi'),b))};a=maps(q,water,settings)
            self.assertEqual(len(a['rows']),81); self.assertTrue(all(0<=r['transformed_percent']<=100 for r in a['rows']))
            r=a['rows'][40];s=simulation({**r,'seed':r['seed_mg_L'],'mult':r['rate_multiplier']});self.assertAlmostEqual(s['rows'][-1]['reactive_mg_L'],r['final_mg_L'],places=6)
            self.assertEqual(len({(r['i'],r['j']) for r in a['plan']}),len(a['plan']))
    def test_bad_bounds(self):
        with self.assertRaises(ValueError):maps({**P,'map':'ph','n':9,'xlo':400,'xhi':150,'ylo':5,'yhi':9},water,settings)
    def test_comparison(self):
        q={**P,'feed':400,'recovery':0}; a=simulation(q); rows=a['rows'][::60]; data='time_h,reactive_mg_L\n'+'\n'.join(f"{r['time_h']},{r['reactive_mg_L']}" for r in rows)
        x=compare({**P,'series':[{**P,'name':'Synthetic','csv':data}]},water,settings);self.assertLess(x['series'][0]['rmse'],1e-6)
    def test_invalid_comparison(self):
        with self.assertRaises(ValueError):compare({**P,'series':[]},water,settings)
if __name__=='__main__':unittest.main()
