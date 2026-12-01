"""Coverage check of unchanged V0.7 kinetics on source workbook; no refitting."""
import csv, math
import numpy as np
from benchmark import load,TRAIN,TEST,P
from silica_model import Water, MW, warnings
from kinetics import simulate

def main():
    summary=[]; curves=[]; seen=set()
    for n,T,ph,I,j,a in load():
        key=(str(n),T,ph,I,tuple(a)); s=dict(run_id=n,source_column=j,temp_C=T,pH=ph,ionic_mol_kg=I,n=len(a),status='evaluated',initial_mg_kg=None,rmse_mg_kg=None,no_change_rmse_mg_kg=None,bias_mg_kg=None,notes='')
        if key in seen:s['status']='excluded identical block'
        elif str(n)=='2003-27':s['status']='excluded suspect units'
        elif any(y[0]<=x[0] for x,y in zip(a,a[1:])):s['status']='excluded non-increasing time'
        elif not 23<=T<=80 or not 2.48<=ph<=9.65 or not .01<=I<=.53:s['status']='excluded outside reported chemistry range'
        elif len(a)<2:s['status']='excluded insufficient data'
        seen.add(key)
        if s['status']=='evaluated':
            arr=np.asarray(a,float); t=(arr[:,0]-arr[0,0])/60; y=arr[:,1]*MW
            try:
                w=Water(feed=y[0],recovery=0,ph=ph,temp=T,ionic=I); pred=np.array([r['reactive_mg_L'] for r in simulate(w,t,.1,1)])
                rm=lambda v:float(np.sqrt(np.mean((v-y)**2)))
                s.update(initial_mg_kg=float(y[0]),rmse_mg_kg=rm(pred),no_change_rmse_mg_kg=rm(y[0]),bias_mg_kg=float(np.mean(pred-y)),notes='; '.join(([f'Time shifted by {arr[0,0]:.6g} min; first observation used as initial'] if arr[0,0]!=0 else [])+list(warnings(w))))
                for tt,yy,pp,raw in zip(t,y,pred,arr[:,0]):curves.append(dict(run_id=n,source_column=j,time_h=tt,source_time_min=raw,observed_mg_kg=yy,predicted_mg_kg=pp))
            except Exception as e:s['status']='solver failure';s['notes']=str(e)
        summary.append(s)
    for file,rows in [('extended_benchmark_summary.csv',summary),('extended_benchmark_curves.csv',curves)]:
        with (P/file).open('w',newline='') as f:out=csv.DictWriter(f,fieldnames=rows[0]);out.writeheader();out.writerows(rows)
    for T in sorted({r['temp_C'] for r in summary}):
        a=[r for r in summary if r['status']=='evaluated' and r['temp_C']==T];print(T,len(a),*[round(math.sqrt(np.mean([r[k]**2 for r in a])),2) for k in ('rmse_mg_kg','no_change_rmse_mg_kg')])
    a=[r for r in summary if r['status']=='evaluated'];print('total',len(a),sum(r['n'] for r in a),*[round(math.sqrt(np.mean([r[k]**2 for r in a])),2) for k in ('rmse_mg_kg','no_change_rmse_mg_kg')]);print('excluded',[(r['run_id'],r['status']) for r in summary if r['status']!='evaluated'])
if __name__=='__main__':main()
