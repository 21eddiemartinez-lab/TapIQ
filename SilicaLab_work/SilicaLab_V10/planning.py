"""Scenario maps and experiment selection. No membrane scaling prediction."""
import numpy as np
from silica_model import evaluate, warnings
from kinetics import simulate

MAPS={
 'ph':('feed','ph',(150,400),(5,9)),
 'temp':('feed','temp',(150,400),(23,40)),
 'recovery':('feed','recovery',(20,60),(60,90)),
}

def maps(p, water, settings):
    mode=p['map']; x,y,_,_=MAPS[mode]; h,s,m=settings(p)
    base=dict(p)
    if mode!='recovery':base.update(recovery=0,cp=1)
    w=water(base); n=int(p['n'])
    if n not in (9,15,21):raise ValueError('Select 9, 15 or 21 grid points per axis.')
    bounds=[float(p[k]) for k in ('xlo','xhi','ylo','yhi')]
    if not np.isfinite(bounds).all() or not (bounds[0]<bounds[1] and bounds[2]<bounds[3]):raise ValueError('Enter finite, increasing map bounds.')
    xs=np.linspace(*bounds[:2],n); ys=np.linspace(*bounds[2:],n)
    rows=[]
    for j,v in enumerate(ys):
        for i,u in enumerate(xs):
            try:q=water({**vars(w),x:float(u),y:float(v)})
            except ValueError as e:raise ValueError(f'Invalid map cell ({u:.3g}, {v:.3g}): {e}') from e
            a=evaluate(q); c=a['evaluated_mg_L']; end=simulate(q,[0,h],s,m)[-1]; loss=end['transformed_mg_L']; outside=not (2<=a['excess_neutral_mmol_kg']<=8 and 23<=q.temp<=80 and .01<=q.ionic<=.53 and 2.48<=q.ph<=9.65)
            rows.append(dict(i=i,j=j,x=float(u),y=float(v),**vars(q),initial_mg_L=c,final_mg_L=end['reactive_mg_L'],transformed_mg_L=loss,transformed_percent=100*loss/c if c else 0,saturation_ratio=a['saturation_ratio'],excess_neutral_mmol_kg=a['excess_neutral_mmol_kg'],outside_support=outside,hours=h,seed_mg_L=s,rate_multiplier=m))
    return dict(map=mode,x_axis=x,y_axis=y,n=n,rows=rows,plan=select(rows,n),warnings=list(warnings(w)),hours=h)

def select(rows,n):
    # Prefer in-domain, measurable partial transformation near 30% loss.
    # Include a low-loss and high-loss bracket; pick distinct conditions.
    used=set(); out=[]
    def pick(role,candidates,key):
        c=[r for r in candidates if (r['i'],r['j']) not in used]
        if not c:return
        r=min(c,key=key);used.add((r['i'],r['j']));out.append(dict(role=role,**r))
    pick('Low-loss reference',rows,lambda r:(r['transformed_percent'],r['initial_mg_L']))
    partial=[r for r in rows if 10<=r['transformed_percent']<=60 and r['transformed_mg_L']>=10]
    pick('Partial transformation',partial,lambda r:(r['outside_support'],abs(r['transformed_percent']-30)))
    def gradient(r):
        i,j=r['i'],r['j']; neighbors=[rows[b*n+a] for a,b in ((i-1,j),(i+1,j),(i,j-1),(i,j+1)) if 0<=a<n and 0<=b<n]
        return max(abs(r['transformed_percent']-q['transformed_percent']) for q in neighbors)
    pick('Sensitive transition', [r for r in rows if gradient(r)>=5],lambda r:(r['outside_support'],-gradient(r)))
    pick('High-loss challenge',[r for r in rows if r['transformed_percent']>=20],lambda r:(r['outside_support'],-r['transformed_percent']))
    return out

def compare(p,water,settings):
    import csv,io
    _,s,m=settings(p); series=p['series']
    if not 1<=len(series)<=4:raise ValueError('Choose one to four experiments.')
    out=[]
    for item in series:
        q=water({**p,**{k:item[k] for k in ('ph','temp','ionic')},'feed':0,'recovery':0,'cp':1})
        reader=csv.DictReader(io.StringIO(item['csv'].lstrip('\ufeff')))
        if not {'time_h','reactive_mg_L'}.issubset(reader.fieldnames or []):raise ValueError('Each CSV requires time_h,reactive_mg_L.')
        pts=np.array([[float(r['time_h']),float(r['reactive_mg_L'])] for r in reader if any(r.values())])
        if not 4<=len(pts)<=2000 or not np.isfinite(pts).all() or pts[0,0]!=0 or np.any(np.diff(pts[:,0])<=0) or np.any(pts[:,1]<0) or pts[-1,0]>720:raise ValueError('Each experiment needs 4–2000 finite observations, increasing time from zero, nonnegative concentration, max 720 h.')
        t,y=pts.T;q=water({**vars(q),'feed':float(y[0])}); pred=simulate(q,t,s,m); name=str(item['name'])[:120]
        rows=[dict(experiment=name,time_h=float(ti),observed_mg_L=float(yi),predicted_mg_L=r['reactive_mg_L'],residual_mg_L=float(yi-r['reactive_mg_L']),**vars(q),seed_mg_L=s,rate_multiplier=m) for ti,yi,r in zip(t,y,pred)]
        rmse=float(np.sqrt(np.mean([r['residual_mg_L']**2 for r in rows])))
        out.append(dict(name=name,rows=rows,rmse=rmse,baseline_rmse=float(np.sqrt(np.mean((y-y[0])**2))),warnings=list(warnings(q))))
    return dict(series=out)
