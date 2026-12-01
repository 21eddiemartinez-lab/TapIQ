"""Generate reproducible SYNTHETIC fixtures; no laboratory data."""
import csv,json
from pathlib import Path
import numpy as np
from assay import forward,fit
P=Path(__file__).parent/'examples_SYNTHETIC'
def main():
    P.mkdir(exist_ok=True);rows=[];truth=[]
    for sample,fast,slow in [('SYNTHETIC_untreated',100,100),('SYNTHETIC_dosed',100-50*(-np.expm1(-.03*15))/(-np.expm1(-.42*15)),150)]:
        for rep in range(1,4):
            p=dict(total=250,fast=fast,slow=slow,nonreactive=250-fast-slow,k_fast=.42,k_slow=.03,baseline=.01,noise_sd=.0005,random_seed=100+rep,interval=.25,duration=30,slope=.02,intercept=0,dilution=10)
            d=forward(p);truth.append(dict(sample_id=sample,replicate=rep,settings=p))
            rows.extend(dict(sample_id=sample,replicate=rep,sample_age_h=24,assay_time_min=r['assay_time_min'],absorbance=r['absorbance'],wavelength_nm=410,total_recoverable_mg_L=250,dilution=10,calibration_id='SYNTHETIC_slope_0.02',data_kind='SYNTHETIC',instrument='simulation',analytical_method='hypothetical kinetic molybdate') for r in d['rows'])
    path=P/'paired_samples_replicates_SYNTHETIC.csv'
    with path.open('w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    (P/'assigned_truth_SYNTHETIC.json').write_text(json.dumps(truth,indent=2))
    result=fit(dict(csv=path.read_text(),slope=.02,intercept=0,dilution=10,k_fast=.42,k_slow=.03,components=2,mode='fixed'))
    (P/'fitted_results_SYNTHETIC.json').write_text(json.dumps(result,indent=2))
    (P/'calibration_SYNTHETIC.csv').write_text('standard_mg_L,absorbance\n0,0\n5,0.1\n10,0.2\n20,0.4\n')
    print(json.dumps(result['replicates']))
if __name__=='__main__':main()
