"""Local product screening and sequential experiment suggestions (not Bayesian optimization)."""
import sqlite3, math, statistics, csv, io, json, itertools
from contextlib import contextmanager
from pathlib import Path
from silica_model import evaluate
from kinetics import simulate
ROOT=Path(__file__).resolve().parent
DB=ROOT/'research.sqlite3'
FIELDS=['campaign','matrix','product','dose_mg_L','replicate','silica_mg_L','ph','temp','ionic','hours','al_mg_L','fe_mg_L','ca_mg_L','mg_mg_L','initial_mg_L','final_mg_L','notes']
NUM=FIELDS[3:4]+FIELDS[5:16]
CONDITION=FIELDS[1:2]+FIELDS[5:14]
@contextmanager
def connect():
    con=sqlite3.connect(DB)
    con.execute('CREATE TABLE IF NOT EXISTS results (campaign TEXT, product TEXT, dose REAL, replicate TEXT, payload TEXT NOT NULL, PRIMARY KEY(campaign,product,dose,replicate))')
    try:
        with con:
            yield con
    finally:
        con.close()

def parse(row):
    r={k:str(row.get(k,'')).strip() for k in FIELDS}
    for k in FIELDS[:3]+['replicate']:
        if not r[k] or len(r[k])>100: raise ValueError('Campaign, matrix, product and replicate are required (max 100 characters).')
    for k in NUM:
        try:r[k]=float(r[k])
        except ValueError:raise ValueError(f'{k} must be numeric; use 0 only for known absence.')
        if not math.isfinite(r[k]) or r[k]<0:raise ValueError(f'Invalid {k}')
    if not (2.48<=r['ph']<=9.65 and 0<=r['temp']<=80 and .001<=r['ionic']<=1 and 0<r['hours']<=720 and r['silica_mg_L']>0 and r['initial_mg_L']>0):raise ValueError('Check pH, temperature, ionic strength, duration and silica.')
    if (r['product'].casefold()=='control') != (r['dose_mg_L']==0):raise ValueError('Use Control at zero dose; all treatments need positive dose.')
    if r['dose_mg_L']==0:r['product']='Control'
    return r

def all_rows():
    with connect() as con:return [json.loads(x[0]) for x in con.execute('SELECT payload FROM results ORDER BY campaign,product,dose,replicate')]

def store(p):
    reader=csv.DictReader(io.StringIO(p['csv'].lstrip('\ufeff')))
    if not set(FIELDS[:-1]).issubset(reader.fieldnames or []):raise ValueError('Use the provided CSV headers.')
    rows=[parse(r) for r in reader if any(r.values())]
    if not 1<=len(rows)<=2000:raise ValueError('Import 1–2000 rows at a time.')
    # Atomic import; never replace an existing replicate silently.
    existing=all_rows(); conditions={r['campaign']:tuple(r[k] for k in CONDITION) for r in existing}
    with connect() as con:
        for r in rows:
            cond=tuple(r[k] for k in CONDITION)
            if conditions.setdefault(r['campaign'],cond)!=cond:raise ValueError('Campaign chemistry, matrix and endpoint must be identical. Use a new campaign ID for changed conditions.')
            try:con.execute('INSERT INTO results VALUES (?,?,?,?,?)',(r['campaign'],r['product'],r['dose_mg_L'],r['replicate'],json.dumps(r)))
            except sqlite3.IntegrityError:raise ValueError('Duplicate replicate: use a unique replicate ID or remove the existing row first.')
    return {'inserted':len(rows),'rows':all_rows()}

def delete(p):
    with connect() as con:
        n=con.execute('DELETE FROM results WHERE campaign=? AND product=? AND dose=? AND replicate=?',(p['campaign'],p['product'],float(p['dose_mg_L']),p['replicate'])).rowcount
    return {'deleted':n,'rows':all_rows()}

def summary(p):
    rows=[r for r in all_rows() if r['campaign']==p['campaign']]; groups={}
    for r in rows:groups.setdefault((r['product'],r['dose_mg_L']),[]).append(r)
    target=float(p.get('target',80))
    if not 0<target<=100:raise ValueError('Target must be 0–100%.')
    def losses(rs):return [100*(1-r['final_mg_L']/r['initial_mg_L']) for r in rs]
    c=groups.get(('Control',0),[]); cl=losses(c); cm=statistics.mean(cl) if cl else None
    reasons=[]
    if len(c)<3:reasons.append('Need at least three independent control bottles.')
    if c and (cm<20 or statistics.mean([r['initial_mg_L']-r['final_mg_L'] for r in c])<20):reasons.append('Control challenge too weak (<20% or <20 mg/L mean loss).')
    if any(r['final_mg_L']>1.05*r['initial_mg_L'] for r in c):reasons.append('Control endpoint exceeds T0 by >5%; check assay interference.')
    if len(c)>1 and cm>0 and statistics.stdev(cl)/cm>.2:reasons.append('Control loss CV >20%; investigate reproducibility.')
    if any(abs(r['initial_mg_L']/r['silica_mg_L']-1)>.05 for r in c):reasons.append('Control T0 differs from target by >5%.')
    result=[]
    for (product,dose),rs in sorted(groups.items()):
        ls=losses(rs); avg=statistics.mean(ls); flags=list(reasons)
        if len(rs)<3:flags.append('Fewer than 3 independent bottles.')
        if any(abs(r['initial_mg_L']/r['silica_mg_L']-1)>.05 for r in rs):flags.append('Treatment T0 differs from target by >5%.')
        if any(r['final_mg_L']>1.05*r['initial_mg_L'] for r in rs):flags.append('Endpoint exceeds T0 by >5%; check assay interference.')
        inhibition=100*(1-avg/cm) if cm is not None and cm>0 and product!='Control' else None
        # Descriptive uncertainty only; shared control and treatment variation, delta method.
        se=None
        if inhibition is not None and len(rs)>1 and len(c)>1:
            se=100*math.sqrt((statistics.stdev(ls)**2/len(rs))/cm**2 + avg**2*(statistics.stdev(cl)**2/len(c))/cm**4)
        result.append(dict(product=product,dose_mg_L=dose,n=len(rs),loss_percent=avg,loss_sd=statistics.stdev(ls) if len(ls)>1 else None,inhibition=inhibition,approx_se=se,eligible=not flags,flags='; '.join(flags)))
    products=list(dict.fromkeys(str(x).strip() for x in p.get('products',[]) if str(x).strip() and str(x).strip().casefold()!='control'))
    doses=sorted(set(float(x) for x in p.get('doses',[])))
    if len(products)>30 or len(doses)>30 or any(not math.isfinite(x) or x<=0 for x in doses):raise ValueError('Use up to 30 products and 30 positive doses.')
    nexts=[]
    if reasons:nexts.append(dict(product='Control',dose_mg_L=0,action='Complete control / resolve QC',reason='; '.join(reasons)))
    else:
        for product in products:
            candidates=[r for r in result if r['product']==product and r['dose_mg_L'] in doses]
            valid=[r for r in candidates if r['eligible']]
            if not doses:continue
            if not valid:
                d=min(candidates,key=lambda r:abs(r['dose_mg_L']-doses[len(doses)//2]))['dose_mg_L'] if candidates else doses[len(doses)//2];nexts.append(dict(product=product,dose_mg_L=d,action='Resolve QC / complete replicates' if candidates else 'Initial screen',reason='No QC-passing dose at this matrix and duration.'));continue
            passed=[r for r in valid if r['inhibition']>=target]
            if passed:
                best=min(passed,key=lambda r:r['dose_mg_L']); lower=[d for d in doses if d<best['dose_mg_L'] and d not in {r['dose_mg_L'] for r in valid}]
                # Lowest untested allowed dose first, to seek lower-cost treatment.
                if lower:nexts.append(dict(product=product,dose_mg_L=min(lower),action='Lower-dose screen',reason='A higher dose met the endpoint target; lower dose is unresolved.'))
                else:nexts.append(dict(product=product,dose_mg_L=best['dose_mg_L'],action='Independent confirmation / mini RO',reason='Lowest observed passing dose among QC-passing candidates; confirm in a new campaign.'))
            else:
                missing=[d for d in doses if d not in {r['dose_mg_L'] for r in valid}]
                if missing:nexts.append(dict(product=product,dose_mg_L=max(missing),action='Additional dose screen',reason='No QC-passing dose reached target; test an unresolved allowed dose.'))
                else:nexts.append(dict(product=product,dose_mg_L=None,action='Deprioritize in this matrix',reason='All allowed doses tested; none met target. Not proof of poor RO performance.'))
    result.sort(key=lambda r:(r['product']!='Control',not r['eligible'],-(r['inhibition'] if r['inhibition'] is not None else -1e9)))
    return dict(rows=result,control_flags=reasons,recommendations=nexts,condition={k:rows[0][k] for k in CONDITION} if rows else None)

def shortlist(p,water,settings):
    h,s,m=settings(p); rows=[]
    concentrations=[float(x) for x in p.get('concentrations',[250,300,350,400])]; phs=[float(x) for x in p.get('phs',[7,7.5,8])]
    if not concentrations or not phs or len(concentrations)*len(phs)>100:raise ValueError('Choose 1–100 candidate combinations.')
    for c,ph in itertools.product(concentrations,phs):
        w=water({**p,'feed':c,'ph':ph,'recovery':0,'cp':1}); a=evaluate(w); end=simulate(w,[0,h],s,m)[-1]; loss=end['transformed_mg_L']; support=2<=a['excess_neutral_mmol_kg']<=8 and 23<=w.temp<=80 and .01<=w.ionic<=.53
        rows.append(dict(silica_mg_L=c,ph=ph,temp=w.temp,ionic=w.ionic,hours=h,loss_mg_L=loss,loss_percent=100*loss/c if c else 0,support=support))
    candidates=[r for r in rows if 20<=r['loss_percent']<=65 and r['loss_mg_L']>=20]
    pick=min(candidates,key=lambda r:(not r['support'],abs(r['loss_percent']-40))) if candidates else None
    low=min(rows,key=lambda r:r['loss_percent']); return dict(rows=rows,challenge=pick,reference=low,scenarios=len(rows))
