import unittest, tempfile, csv, io
from pathlib import Path
import decision
from lab import water,settings
from test_app import P

def rows(product='Control',dose=0,final=200,n=3,**changes):
    return [dict(campaign='SYNTHETIC',matrix='NaCl model matrix',product=product,dose_mg_L=dose,replicate=str(i+1),silica_mg_L=400,ph=7,temp=25,ionic=.1,hours=48,al_mg_L=0,fe_mg_L=0,ca_mg_L=0,mg_mg_L=0,initial_mg_L=400,final_mg_L=final,notes='SYNTHETIC NOT EXPERIMENTAL',**{})|changes for i in range(n)]
def payload(rs):
    b=io.StringIO();w=csv.DictWriter(b,fieldnames=decision.FIELDS);w.writeheader();w.writerows(rs);return {'csv':b.getvalue()}
class Tests(unittest.TestCase):
    def setUp(self):self.temp=tempfile.TemporaryDirectory();self.orig=decision.DB;decision.DB=Path(self.temp.name)/'test.sqlite3'
    def tearDown(self):decision.DB=self.orig;self.temp.cleanup()
    def test_persistence_and_inhibition(self):
        decision.store(payload(rows()+rows('A',5,380)+rows('B',5,300)));a=decision.summary(dict(campaign='SYNTHETIC',products=['A','B','C'],doses=[2,5,10],target=80));self.assertEqual(len(decision.all_rows()),9);self.assertAlmostEqual(a['rows'][1]['inhibition'],90);self.assertEqual([r['dose_mg_L'] for r in a['recommendations']],[2,10,5]);self.assertEqual(a['control_flags'],[])
    def test_weak_control(self):
        decision.store(payload(rows(final=380)+rows('A',5,395)));a=decision.summary(dict(campaign='SYNTHETIC',products=['A'],doses=[2,5,10]));self.assertTrue(a['control_flags']);self.assertFalse(a['rows'][1]['eligible']);self.assertEqual(a['recommendations'][0]['product'],'Control')
    def test_atomic_duplicate(self):
        decision.store(payload(rows()));
        with self.assertRaises(ValueError):decision.store(payload(rows('A',5,380)+rows()))
        self.assertEqual(len(decision.all_rows()),3)
    def test_matrix_guard(self):
        decision.store(payload(rows()));
        with self.assertRaises(ValueError):decision.store(payload(rows('A',5,380,al_mg_L=.1)))
        self.assertEqual(len(decision.all_rows()),3)
    def test_delete(self):
        r=rows()[0];decision.store(payload([r]));self.assertEqual(decision.delete(r)['deleted'],1);self.assertEqual(decision.all_rows(),[])
    def test_shortlist(self):
        a=decision.shortlist(P,water,settings);self.assertEqual(a['scenarios'],12);self.assertTrue(20<=a['challenge']['loss_percent']<=65);self.assertLess(a['reference']['loss_percent'],a['challenge']['loss_percent'])
    def test_incomplete(self):
        decision.store(payload(rows()+rows('A',2,380,n=1)));a=decision.summary(dict(campaign='SYNTHETIC',products=['A'],doses=[2,5,10]));self.assertEqual(a['recommendations'][0]['dose_mg_L'],2);self.assertFalse(a['rows'][1]['eligible'])
if __name__=='__main__':unittest.main()
