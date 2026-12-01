"""Local SilicaLab UI server; no cloud, no external frontend libraries."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import json, csv, io, math, threading, webbrowser, argparse
import numpy as np
from scipy.optimize import minimize_scalar
from silica_model import Water, evaluate, warnings
from kinetics import simulate
from planning import maps, compare
import decision
import assay
import fate
from behavior import assess
ROOT=Path(__file__).resolve().parent
CALCULATION_LOCK=threading.Lock()  # LSODA is not reentrant across requests.

def read_csv(name):
    with (ROOT/name).open(newline='',encoding='utf-8') as f: return list(csv.DictReader(f))

def water(p):
    w=Water(**{k:float(p[k]) for k in ('feed','recovery','ph','temp','ionic','cp')})
    if not (0<=w.feed<=1500 and 0<=w.recovery<=95 and 2.48<=w.ph<=9.65 and 0<=w.temp<=80 and .001<=w.ionic<=1 and 1<=w.cp<=2 and evaluate(w)['evaluated_mg_L']<=2000):
        raise ValueError('Inputs outside app bounds; evaluated silica must be ≤ 2000 mg/L.')
    return w

def settings(p):
    h=float(p['hours']); seed=float(p['seed']); mult=float(p['mult'])
    if not (0<h<=720 and .0001<=seed<=100 and .0001<=mult<=100): raise ValueError('Check duration (0–720 h), seed and rate multiplier (0.0001–100).')
    return h,seed,mult

def clean(x):
    if isinstance(x,dict): return {k:clean(v) for k,v in x.items()}
    if isinstance(x,list): return [clean(v) for v in x]
    if isinstance(x,(float,np.floating)) and not math.isfinite(x):return None
    return x

def simulation(p):
    w=water(p); h,s,m=settings(p); t=np.linspace(0,h,241); rows=simulate(w,t,s,m); a=evaluate(w)
    for r in rows:r.update({**vars(w),'seed_mg_L':s,'rate_multiplier':m})
    target=.9*a['evaluated_mg_L']; v=np.array([r['reactive_mg_L'] for r in rows]); hit=np.flatnonzero(v<=target) if a['evaluated_mg_L']>0 else []
    t10=None
    if len(hit):
        j=int(hit[0]); t10=float(np.interp(target,[v[j],v[j-1]],[t[j],t[j-1]])) if j else 0
    return dict(metrics=a,rows=rows,warnings=list(warnings(w)),t10=t10)

def sweep(p):
    w=water(p); h,s,m=settings(p); axis=p['axis']; allowed={'recovery':(0,95),'ph':(2.48,9.65),'temp':(0,80),'ionic':(.001,1),'feed':(0,1500)}
    if axis not in allowed: raise ValueError('Unknown sweep variable.')
    lo,hi=float(p['lo']),float(p['hi']); a,b=allowed[axis]
    if not a<=lo<hi<=b: raise ValueError(f'Choose increasing bounds within {a}–{b}.')
    out=[]
    for x in np.linspace(lo,hi,25):
        q=water({**vars(w),axis:float(x)}); e=evaluate(q); end=simulate(q,[0,h],s,m)[-1]; c=e['evaluated_mg_L'];out.append(dict(value=float(x),initial_mg_L=c,final_mg_L=end['reactive_mg_L'],transformed_percent=100*end['transformed_mg_L']/c if c else 0,saturation_ratio=e['saturation_ratio'],outside_support=not 2<=e['excess_neutral_mmol_kg']<=8,**vars(q),hours=h,seed_mg_L=s,rate_multiplier=m))
    return {'rows':out,'axis':axis,'warnings':list(warnings(w))}

def fit(p):
    w0=water({**p,'feed':0,'recovery':0,'cp':1}); _,s,_=settings(p)
    rd=csv.DictReader(io.StringIO(p['csv'].lstrip('\ufeff')))
    if not {'time_h','reactive_mg_L'}.issubset(rd.fieldnames or []):raise ValueError('CSV requires time_h,reactive_mg_L headers.')
    pts=np.array([[float(r['time_h']),float(r['reactive_mg_L'])] for r in rd if any(r.values())],float)
    if len(pts)<4 or len(pts)>2000 or not np.isfinite(pts).all() or pts[0,0]!=0 or (np.diff(pts[:,0])<=0).any() or (pts[:,1]<0).any() or pts[-1,0]>720:raise ValueError('Use 4–2000 finite rows, increasing time from zero, ≤720 h, nonnegative silica.')
    t,y=pts.T; w=water({**vars(w0),'feed':float(y[0]),'recovery':0,'cp':1}); e=evaluate(w)
    if e['saturation_ratio']<=1:raise ValueError('Initial measured silica is not supersaturated; multiplier is not identifiable with this model.')
    def predict(m): return np.array([r['reactive_mg_L'] for r in simulate(w,t,s,m)])
    base=predict(1); opt=minimize_scalar(lambda z: np.mean((predict(10**z)-y)**2),bounds=(-4,2),method='bounded'); m=10**opt.x; pred=predict(m)
    if not opt.success:raise ValueError('Optimizer did not converge.')
    return dict(mult=m,base_rmse=float(np.sqrt(np.mean((base-y)**2))),fit_rmse=float(np.sqrt(np.mean((pred-y)**2))),rows=[dict(time_h=float(a),observed_mg_L=float(b),base_mg_L=float(c),fitted_mg_L=float(d),rate_multiplier=m,ph=w.ph,temp=w.temp,ionic=w.ionic,seed_mg_L=s) for a,b,c,d in zip(t,y,base,pred)],warnings=list(warnings(w))+(['Fit near search bound; multiplier may not be identifiable.'] if opt.x<-3.95 or opt.x>1.95 else []))

class Handler(BaseHTTPRequestHandler):
    def send(self,data,kind,status=200):
        self.send_response(status);self.send_header('Content-Type',kind);self.send_header('Content-Length',str(len(data)));self.send_header('Cache-Control','no-store');self.end_headers();self.wfile.write(data)
    def js(self,obj,status=200):self.send(json.dumps(clean(obj),allow_nan=False).encode(),'application/json',status)
    def do_GET(self):
        self.path=self.path.split('?',1)[0]
        if self.path=='/':self.send((ROOT/'fate.html').read_bytes(),'text/html; charset=utf-8')
        elif self.path=='/advanced':self.send((ROOT/'index.html').read_bytes(),'text/html; charset=utf-8')
        elif self.path=='/assay':self.send((ROOT/'assay.html').read_bytes(),'text/html; charset=utf-8')
        elif self.path=='/api/audit':self.js(json.loads((ROOT/'benchmark_v09.json').read_text()))
        elif self.path=='/api/version':self.js({'version':'0.10','build':'silica-fate-workflow'})
        elif self.path=='/api/bench':self.js({'summary':read_csv('benchmark_summary.csv'),'curves':read_csv('benchmark_curves.csv'),'inventory':read_csv('dataset_inventory.csv')})
        elif self.path=='/api/extended':self.js({'summary':read_csv('extended_benchmark_summary.csv'),'curves':read_csv('extended_benchmark_curves.csv')})
        elif self.path=='/api/literature':
            from benchmark import load
            self.js({'runs':[dict(run_id=str(n),temp=T,ph=ph,ionic=I,source_column=j,points=[dict(time_min=t,reported_mmol_kg=c) for t,c in pts]) for n,T,ph,I,j,pts in load()]})
        elif self.path=='/api/research':self.js({'rows':decision.all_rows()})
        elif self.path=='/api/science':self.send((ROOT/'SCIENCE.md').read_bytes(),'text/plain; charset=utf-8')
        else:self.send(b'Not found','text/plain',404)
    def do_POST(self):
        try:
            n=int(self.headers.get('Content-Length','0'))
            if n>1000000:raise ValueError('Upload too large.')
            try:p=json.loads(self.rfile.read(n) or b'{}')
            except json.JSONDecodeError:raise ValueError('Request body is not valid JSON.') from None
            if not isinstance(p,dict):raise ValueError('Request body must be a JSON object.')
            f={'/api/fate':fate.predict,'/api/fate/assay':fate.assay_view,'/api/fate/compare':fate.compare,'/api/assay/equivalent':assay.equivalent_fits,'/api/assay/forward':assay.forward,'/api/assay/fit':assay.fit,'/api/assay/calibration':assay.fit_calibration,'/api/research/import':decision.store,'/api/research/delete':decision.delete,'/api/research/summary':decision.summary,'/api/research/shortlist':lambda p:decision.shortlist(p,water,settings),'/api/behavior':lambda p:assess(water(p),*settings(p)),'/api/sim':simulation,'/api/sweep':sweep,'/api/fit':fit,'/api/map':lambda p:maps(p,water,settings),'/api/compare':lambda p:compare(p,water,settings)}.get(self.path)
            if f is None:self.js({'error':'Unknown operation'},404);return
            with CALCULATION_LOCK:
                result=f(p)
            self.js(result)
        except KeyError as e:self.js({'error':f'Missing required input: {e.args[0]}'},400)
        except Exception as e:self.js({'error':str(e)},400)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--port',type=int,default=8765);ap.add_argument('--no-browser',action='store_true');args=ap.parse_args()
    server=ThreadingHTTPServer(('127.0.0.1',args.port),Handler);url=f'http://127.0.0.1:{server.server_port}'
    print('SilicaLab V0.10 running at '+url+' — close this window to stop.',flush=True)
    if not args.no_browser: threading.Timer(.5,lambda:webbrowser.open(url)).start()
    try:server.serve_forever()
    except KeyboardInterrupt:pass
    finally:server.server_close()
