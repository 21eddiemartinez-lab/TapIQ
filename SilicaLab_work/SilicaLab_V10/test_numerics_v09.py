import unittest
import numpy as np
from scipy.integrate import solve_ivp
from silica_model import Water,evaluate,MW
from kinetics import simulate,published_k,geometry

class NumericalVerification(unittest.TestCase):
    def test_v08_reference(self):
        r=simulate(Water(feed=350,recovery=0),[0,48])[-1]
        self.assertAlmostEqual(r['reactive_mg_L'],205.35,delta=.01)
    def test_independent_solver_convergence(self):
        for ph,temp in ((5.66,23),(7,25),(8.5,80)):
            w=Water(feed=600,recovery=0,ph=ph,temp=temp)
            e=evaluate(w);alpha=e['neutral_fraction'];eq=e['monomer_eq_mg_L'];times=np.r_[0,np.geomspace(.0001,48,80)]
            def rhs(t,y):
                c=max(eq,y[0]);excess=max(0,(alpha*c-e['neutral_eq_mg_L'])/MW)
                return [-published_k(w)*geometry(w,c,600)[0]*excess**4*MW*3600/alpha]
            independent=solve_ivp(rhs,(0,48),[600.],method='Radau',rtol=1e-10,atol=1e-10,t_eval=times)
            reference=simulate(w,times)
            self.assertTrue(independent.success)
            self.assertLess(np.max(np.abs(independent.y[0]-[r['reactive_mg_L'] for r in reference])),.001)
            for r in reference:self.assertAlmostEqual(r['reactive_mg_L']+r['transformed_mg_L'],600)
    def test_constant_area_analytic_solution(self):
        w=Water(feed=350,recovery=0);e=evaluate(w);alpha=e['neutral_fraction'];delta=350-e['monomer_eq_mg_L'];area=12
        coefficient=published_k(w)*area*alpha**3/MW**3*3600
        for r in simulate(w,[0,.1,1,48],constant_area=area):
            exact=e['monomer_eq_mg_L']+delta/(1+3*coefficient*r['time_h']*delta**3)**(1/3)
            self.assertAlmostEqual(r['reactive_mg_L'],exact,delta=.0001)
if __name__=='__main__':unittest.main()
