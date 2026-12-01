"""Reproducible run-grouped diagnostics; never fits on evaluation runs.
Source data and V0.8 benchmark outputs remain unchanged. All errors here exclude
the observation used as initial condition. Concentration basis is mg/kg water;
the reference engine still assumes numerical mg/L == mg/kg water.
"""
import csv
import json
from dataclasses import replace
import numpy as np
from benchmark import load, TRAIN, TEST, P
from silica_model import Water, MW
from kinetics import simulate
from legacy_kinetics_v08 import simulate as legacy_simulate

def scores(error, baseline):
    return dict(n=len(error),rmse=float(np.sqrt(np.mean(error**2))),mae=float(np.mean(abs(error))),bias=float(np.mean(error)),baseline_rmse=float(np.sqrt(np.mean(baseline**2))))

def aggregate(runs):
    return dict(runs=len(runs),n=sum(r['n'] for r in runs),rmse=float(np.sqrt(np.mean([r['rmse']**2 for r in runs]))),mae=float(np.mean([r['mae'] for r in runs])),bias=float(np.mean([r['bias'] for r in runs])),baseline_rmse=float(np.sqrt(np.mean([r['baseline_rmse']**2 for r in runs]))))

def main():
    runs=[];excluded=[];seen=set()
    for name,T,ph,I,col,pts in load():
        key=(str(name),T,ph,I,tuple(pts)); reason=None
        if key in seen: reason='identical duplicate'
        elif str(name)=='2003-27': reason='suspect concentration units'
        elif any(b[0]<=a[0] for a,b in zip(pts,pts[1:])):reason='non-increasing time'
        elif not(23<=T<=80 and 2.48<=ph<=9.65 and .01<=I<=.53):reason='outside reported chemistry range'
        elif len(pts)<2:reason='insufficient observations'
        seen.add(key)
        if reason:
            excluded.append(dict(run_id=name,source_column=col,reason=reason));continue
        arr=np.asarray(pts,float);t=(arr[:,0]-arr[0,0])/60;y=arr[:,1]*MW
        w=Water(feed=y[0],recovery=0,ph=ph,temp=T,ionic=I)
        pred=np.array([r['reactive_mg_L'] for r in legacy_simulate(w,t)])
        improved=np.array([r['reactive_mg_L'] for r in simulate(w,t)])
        split='training reference' if str(name) in TRAIN else 'original holdout' if str(name) in TEST else 'expanded evaluation'
        rows=[dict(time_h=float(tt),source_time_min=float(raw),observed_mg_kg=float(yy),predicted_mg_kg=float(pp),residual_mg_kg=float(pp-yy),scored=i>0) for i,(tt,raw,yy,pp) in enumerate(zip(t,arr[:,0],y,pred))]
        for row,current in zip(rows,improved):row['v09_predicted_mg_kg']=float(current)
        runs.append(dict(v09_rmse=float(np.sqrt(np.mean((improved[1:]-y[1:])**2))),max_numerical_change_mg_kg=float(np.max(abs(improved-pred))),run_id=str(name),source_column=col,temp_C=T,pH=ph,ionic_mol_kg=I,initial_mg_kg=float(y[0]),split=split,pH_band='<6' if ph<6 else '6–8' if ph<=8 else '>8',ionic_band='<0.05' if I<.05 else '0.05–0.15' if I<=.15 else '>0.15',initial_band='<500' if y[0]<500 else '500–1000' if y[0]<=1000 else '>1000',**scores((pred-y)[1:],(y[0]-y)[1:]),rows=rows,notes=f'First observation at {arr[0,0]:g} min initializes model; excluded from scoring. pKa/pKw remain 25 C approximations.'))
    groups={}
    for field in ('split','temp_C','pH_band','ionic_band','initial_band'):
        groups[field]=[dict(group=str(v),**aggregate([r for r in runs if r[field]==v])) for v in sorted({r[field] for r in runs},key=str)]
    w=Water(feed=350,recovery=0);base=simulate(w,[0,48])[-1]['reactive_mg_L']; sensitivity=[]
    for parameter,vals in [('seed',(.01,.1,1)),('mult',(.5,1,2)),('pka',(9.65,9.85,10.05)),('pkw',(13.8,14,14.2)),('ionic',(.05,.1,.2)),('temp',(23,25,30))]:
        for value in vals:
            q=replace(w,**{parameter:value}) if parameter not in ('seed','mult') else w
            kw={parameter:value} if parameter in ('seed','mult') else {}
            endpoint=simulate(q,[0,48],**kw)[-1]['reactive_mg_L']
            sensitivity.append(dict(parameter=parameter,value=value,endpoint_mg_L=endpoint,difference_mg_L=endpoint-base))
    report=dict(model='V0.8 preserved reference',scoring='Equal-run weighting; excludes initial condition; predicted minus observed residuals',validation='Literature benchmark, not independent experimental validation',overall=aggregate(runs),groups=groups,runs=runs,excluded=excluded,sensitivity=sensitivity)
    (P/'benchmark_v09.json').write_text(json.dumps(report,indent=2),encoding='utf-8')
    flat=[{k:v for k,v in r.items() if k not in ('rows',)} for r in runs]
    with (P/'benchmark_v09_runs.csv').open('w',newline='',encoding='utf-8') as f:
        writer=csv.DictWriter(f,fieldnames=list(flat[0]));writer.writeheader();writer.writerows(flat)
    print(json.dumps(report['overall']));print(json.dumps(groups['split']))
if __name__=='__main__':main()
