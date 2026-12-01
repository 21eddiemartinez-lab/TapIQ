"""Numerical results view of the inherited bulk model; no added deposition physics."""
from dataclasses import replace
import numpy as np
from kinetics import simulate, VM
from silica_model import MW
import math
from speciation import speciation
from silica_model import evaluate, warnings

def assess(w,h,seed,mult):
    # Include actual requested times, not interpolation of a coarse grid.
    checkpoints=sorted({0.,float(h),*[t for t in (1/60,5/60,15/60,.5,1,2,4,8,24,48,72,168) if t<h]})
    times=sorted(set(checkpoints)|set(np.linspace(0,h,241).tolist())|set(np.geomspace(max(h*1e-7,1e-10),h,180).tolist()))
    bulk=replace(w,cp=1.)
    seeds=sorted({max(.0001,seed/10),seed,min(100.,seed*10)})
    def parcel(q):
        a=evaluate(q); c=a['evaluated_mg_L']; runs=[simulate(q,times,s,mult) for s in seeds]; rows=[]
        central=runs[seeds.index(seed)]
        for i,r in enumerate(central):
            vals=[x[i]['reactive_mg_L'] for x in runs]; t=r['time_h']; loss=r['transformed_mg_L']
            d=r['equivalent_diameter_nm']; volume_m3_L=loss/(MW*1000)*VM; radius=d*1e-9/2; count=volume_m3_L/(4*math.pi*radius**3/3) if loss>0 and math.isfinite(radius) and radius>0 else None; area=3*volume_m3_L/radius if count is not None else None
            rows.append(dict(critical_diameter_nm=d,kinetic_area_cm2_kg=r['area_cm2_kg'],conditional_particles_L=count,conditional_area_m2_L=area,time_h=t,reactive_mg_L=r['reactive_mg_L'],transformed_mg_L=loss,transformed_percent=100*loss/c if c else 0,reactive_low_mg_L=min(vals),reactive_high_mg_L=max(vals),equilibrium_mg_L=a['monomer_eq_mg_L']))
        return dict(metrics=a,rows=rows,checkpoints=[r for r in rows if r['time_h'] in checkpoints],warnings=list(warnings(q)))
    b=parcel(bulk); surface=parcel(w) if w.cp!=1 else None
    return dict(speciation=speciation(w),bulk=b,surface=surface,conditions={**vars(w),'hours':h,'seed':seed,'mult':mult},seed_values=seeds)
