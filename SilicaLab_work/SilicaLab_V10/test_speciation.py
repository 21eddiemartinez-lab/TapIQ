import unittest,math
from speciation import equilibrium,speciation,charge_weights,FAMILIES
from silica_model import Water
from behavior import assess
from kinetics import VM
class SpeciesTests(unittest.TestCase):
    def test_balance(self):
        for c in (0,1,50,350,1000,2000):
            for ph in (2.48,7,9.65):
                for I in (.001,.1,.5):
                    for solid in (False,True):
                        a=equilibrium(c,ph,I,solid);self.assertAlmostEqual(sum(a['groups'].values()),c,places=6);self.assertTrue(all(x>=0 for x in a['groups'].values()))
                        if solid:self.assertLessEqual(a['saturation_ratio'],1+1e-10)
    def test_dimer_mass_action(self):
        a=equilibrium(350,7,.1);x=next(r['molecule_mol_L'] for r in a['rows'] if r['family']=='monomer' and r['charge']==0);d=next(r['molecule_mol_L'] for r in a['rows'] if r['family']=='dimer' and r['charge']==0);self.assertAlmostEqual(d/x**2,10**1.3)
    def test_charge(self):
        p=FAMILIES['monomer'][2];self.assertGreater(charge_weights(p,9,.1)[1],charge_weights(p,7,.1)[1])
    def test_domain(self):
        self.assertFalse(speciation(Water(temp=30))['available']);self.assertFalse(speciation(Water(ionic=.6))['available'])
    def test_geometry(self):
        r=assess(Water(feed=350,recovery=0),48,.1,1)['bulk']['rows'][-1];d=r['critical_diameter_nm']*1e-9; self.assertAlmostEqual(r['conditional_area_m2_L'],math.pi*d*d*r['conditional_particles_L'],places=8)
    def test_seed_not_counted(self):
        r=assess(Water(feed=350,recovery=0),48,.1,1)['bulk']['rows'][0];self.assertIsNone(r['conditional_particles_L'])
if __name__=='__main__':unittest.main()
