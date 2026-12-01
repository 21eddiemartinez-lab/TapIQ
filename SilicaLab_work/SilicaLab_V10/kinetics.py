"""Exploratory Scott-inspired closed-parcel kinetics; not experimentally validated."""
import math, argparse, csv
import numpy as np
from scipy.integrate import solve_ivp
from silica_model import Water, evaluate, MW, R, EA, warnings

SIGMA = .080 # J/m2
VM = 27.2e-6 # m3/mol

def published_k(w):
    # mmol^-3 cm^-2 s^-1; first correction applied, second unverified
    return .3822*math.exp(-EA/(R*(w.temp+273.15)))*10**(.8*(w.ph-w.pkw))*w.ionic**.65

def geometry(w,c,c0,seed=.1):
    a=evaluate(w); alpha=a['neutral_fraction']; s=alpha*c/a['neutral_eq_mg_L']
    if s<=1: return 0., float('nan')
    radius=2*SIGMA*VM/(R*(w.temp+273.15)*math.log(s))
    # Neutral monomer disappearance as used in published Eq.20.
    # Effective seed offset is our numerical assumption, not a measured colloid pool.
    converted_mol=alpha*max(0,c0-c+seed)/MW/1000
    area_cm2=3*converted_mol*VM/radius*1e4
    return area_cm2,2*radius*1e9

def simulate(w,times,seed=.1,mult=1.,constant_area=None):
    times=np.asarray(times,dtype=float)
    if times.ndim!=1 or len(times)==0 or not np.all(np.isfinite(times)) or times[0]<0 or np.any(np.diff(times)<=0): raise ValueError('Times must be increasing, finite, nonnegative.')
    if not math.isfinite(seed) or seed<=0 or not math.isfinite(mult) or mult<=0: raise ValueError('Seed and multiplier must be positive finite.')
    if constant_area is not None and (not math.isfinite(constant_area) or constant_area<=0): raise ValueError('Constant area must be positive finite.')
    a=evaluate(w); c0=a['evaluated_mg_L']; eq=a['monomer_eq_mg_L']; alpha=a['neutral_fraction']; k=published_k(w)*mult
    def rhs(t,y):
        c=max(eq,float(y[0])); excess=max(0,(alpha*c-a['neutral_eq_mg_L'])/MW)
        area=geometry(w,c,c0,seed)[0] if constant_area is None else constant_area
        # Interpret Eq.21 as neutral monomer loss; convert to total reactive pool at fixed pH.
        return [-k*area*excess**4*MW*3600/alpha]
    if c0<=eq or times[-1]==0: c=np.full(len(times),c0)
    else:
        # Tightened after independent Radau comparison detected 0.004 mg/L
        # disagreement at the legacy tolerance during seed-driven induction.
        sol=solve_ivp(rhs,(0,times[-1]),[c0],t_eval=times,rtol=1e-11,atol=1e-11,method='LSODA')
        if not sol.success: raise RuntimeError(sol.message)
        c=np.clip(sol.y[0],eq,c0)
        # Dense-output roundoff at t=0 must not create a spurious particle pool.
        c[times==0]=c0
    return [dict(time_h=float(t),reactive_mg_L=float(x),transformed_mg_L=float(c0-x),area_cm2_kg=geometry(w,x,c0,seed)[0],equivalent_diameter_nm=geometry(w,x,c0,seed)[1]) for t,x in zip(times,c)]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for name,d in vars(Water(feed=300,recovery=0)).items(): p.add_argument('--'+name,type=float,default=d)
    p.add_argument('--seed',type=float,default=.1);p.add_argument('--mult',type=float,default=1);p.add_argument('--hours',type=float,default=48);p.add_argument('--output',default='curve.csv'); args=p.parse_args()
    w=Water(**{k:getattr(args,k) for k in vars(Water())}); rows=simulate(w,np.linspace(0,args.hours,97),args.seed,args.mult)
    with open(args.output,'w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
    print('EXPLORATORY: not validated; no membrane prediction. Published k=',published_k(w))
    for msg in warnings(w): print('WARNING:',msg)
