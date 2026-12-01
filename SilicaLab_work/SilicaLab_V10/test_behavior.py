import unittest
from behavior import assess
from silica_model import Water
class BehaviorTests(unittest.TestCase):
    def test_mass(self):
        a=assess(Water(feed=350,recovery=0),48,.1,1)['bulk']; self.assertAlmostEqual(a['rows'][0]['reactive_mg_L'],350)
        for r in a['rows']:
            self.assertAlmostEqual(r['reactive_mg_L']+r['transformed_mg_L'],350)
            self.assertLessEqual(r['reactive_low_mg_L'],r['reactive_mg_L']);self.assertGreaterEqual(r['reactive_high_mg_L'],r['reactive_mg_L'])
        self.assertIn(5/60,[r['time_h'] for r in a['checkpoints']])
    def test_enriched(self):
        a=assess(Water(feed=40,recovery=80,cp=1.2),24,.1,1)
        self.assertAlmostEqual(a['bulk']['metrics']['evaluated_mg_L'],200);self.assertAlmostEqual(a['surface']['metrics']['evaluated_mg_L'],240)
    def test_no_transformation(self):
        a=assess(Water(feed=50,recovery=0),.02,.1,1);self.assertIsNone(a['surface']);self.assertEqual(a['bulk']['rows'][-1]['transformed_mg_L'],0)
if __name__=='__main__':unittest.main()
