import csv, pathlib, math
import numpy as np
from scipy.optimize import minimize_scalar
from kinetics import simulate
from silica_model import Water, MW
P=pathlib.Path(__file__).parent
TRAIN={'2006-5','2006-7','2006-3','2006-8','2004-5'}
TEST={'2006-4','2006-10','2005-10'}
# Preselected room-temperature runs, with pH <=8.3. Other conditions are not included in calibration.
def load():
    import openpyxl
    s=openpyxl.load_workbook(P/'SupplementaryData_SilicaPolymerization.xlsx',data_only=True).active
    runs=[]
    for j in range(1,s.max_column+1,3):
        name,T,pH,I=[s.cell(i,j+1).value for i in range(1,5)]
        if not name: continue
        pts=[(s.cell(i,j).value,s.cell(i,j+1).value) for i in range(7,s.max_row+1) if isinstance(s.cell(i,j).value,(int,float)) and isinstance(s.cell(i,j+1).value,(int,float))]
        runs.append((name,T,pH,I,j,pts))
    return runs

def main():
    allruns=load(); print('blocks',len(allruns),'points',sum(len(r[-1]) for r in allruns),'unique IDs',len(set(r[0] for r in allruns)))
    # Retain raw fields and mark anomalous values; do not guess corrected units.
    with open(P/'dataset_inventory.csv','w',newline='') as f:
        wr=csv.writer(f);wr.writerow(['run_id','temperature_C','pH','ionic_mol_kg','source_column','n','initial_time_min','initial_reported_mmol_kg','last_time_min','last_reported_mmol_kg','selection'])
        for n,T,p,I,j,a in allruns:
            status='train' if n in TRAIN else 'test' if n in TEST else 'not used'
            if n=='2003-27':status='not used: suspected units mismatch'
            if n in ('2003-21','2006-1'):status='not used: repeated run ID'
            wr.writerow([n,T,p,I,j,len(a),*a[0],*a[-1],status])
    runs=[]
    for n,T,p,I,j,a in allruns:
        if n not in TRAIN|TEST:continue
        a=np.asarray(a,float); t=a[:,0]/60; o=a[:,1]*MW
        assert t[0]==0 and np.all(np.diff(t)>0)
        w=Water(feed=o[0],recovery=0,ph=p,temp=T,ionic=I)
        runs.append((n,'train' if n in TRAIN else 'test',w,t,o))
    def pred(w,t,m,seed=.1):return np.array([x['reactive_mg_L'] for x in simulate(w,t,seed,m)])
    def objective(logm):return np.mean([np.mean((pred(w,t,10**logm)-o)**2) for n,s,w,t,o in runs if s=='train'])
    fit=minimize_scalar(objective,bounds=(-4,4),method='bounded',options={'xatol':1e-5}); m=10**fit.x; print('multiplier',m,'fit',fit.success)
    summary=[]; rows=[]
    for n,s,w,t,o in runs:
        p=pred(w,t,m); u=pred(w,t,1); base=np.full(len(o),o[0]); rm=lambda x:float(np.sqrt(np.mean((x-o)**2)))
        z=[n,s,w.ph,w.temp,w.ionic,o[0],len(o),rm(u),rm(p),rm(base),float(np.mean(p-o))];summary.append(z); print(z)
        for x,a,b,c in zip(t,o,p,u):rows.append([n,s,x,a,b,c,b-a])
    for s in ('train','test'):
        a=np.array([r[7:10] for r in summary if r[1]==s]);print(s,'run-weighted RMSE',np.sqrt(np.mean(a*a,axis=0)))
    for fn,h,data in [('benchmark_summary.csv',['run_id','split','pH','temp_C','ionic_mol_kg','initial_mg_kg','n','raw_rmse_mg_kg','fit_rmse_mg_kg','no_change_rmse_mg_kg','fit_bias_mg_kg'],summary),('benchmark_curves.csv',['run_id','split','time_h','observed_mg_kg','calibrated_mg_kg','uncalibrated_mg_kg','residual_mg_kg'],rows)]:
        with open(P/fn,'w',newline='') as f:wr=csv.writer(f);wr.writerow(h);wr.writerows(data)
    (P/'fit_multiplier.txt').write_text(str(m)+'\n')
if __name__=='__main__':main()
