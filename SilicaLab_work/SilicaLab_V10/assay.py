"""Operational molybdate response, independent of bulk aging and molecular speciation.
All sample concentrations mg/L as SiO2; assay time minutes; rates min^-1.
See SCIENCE_V09.md for equations, calibration conventions and uncertainty limits.
"""
import csv
import io
import math
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.optimize._numdiff import approx_derivative
from scipy.stats import t as student_t, f as f_dist
from scipy.optimize import lsq_linear
from units import to_sio2, check_unit

ENDPOINTS = (1, 5, 10, 15, 20, 30)

def number(p, key, default=None, lo=-math.inf, hi=math.inf):
    x = float(p.get(key, default))
    if not math.isfinite(x) or not lo <= x <= hi:
        raise ValueError(f'{key} must be finite in [{lo}, {hi}].')
    return x

def calibration(p):
    return (number(p, 'slope', .02, 1e-12, 1e6),
            number(p, 'intercept', 0), number(p, 'dilution', 10, 1, 1e9))

def response(t, concentrations, rates, slope, dilution, baseline):
    parts = slope / dilution * np.asarray(concentrations)[None, :] * (-np.expm1(-np.asarray(t)[:, None] * np.asarray(rates)))
    return baseline + parts.sum(axis=1), parts

def forward(p):
    slope, intercept, dilution = calibration(p)
    c = [number(p, 'fast', 100, 0, 1e6), number(p, 'slow', 100, 0, 1e6)]
    non = number(p, 'nonreactive', 50, 0, 1e6)
    total = number(p, 'total', sum(c) + non, 0, 1e6)
    if not math.isclose(total, sum(c) + non, rel_tol=1e-9, abs_tol=1e-8):
        raise ValueError('Assigned fast + slow + non-reactive must equal total silica.')
    rates = [number(p, 'k_fast', .42, 1e-6, 100), number(p, 'k_slow', .03, 1e-6, 100)]
    duration = number(p, 'duration', 30, .01, 1440)
    interval = number(p, 'interval', .25, .001, 1440)
    if duration / interval > 10000: raise ValueError('Maximum 10001 measurements.')
    t = np.unique(np.r_[np.arange(0, duration, interval), duration])
    baseline = intercept + number(p, 'baseline', 0)
    noise = number(p, 'noise_sd', 0, 0, 10)
    y, parts = response(t, c, rates, slope, dilution, baseline)
    measured = y + np.random.default_rng(int(number(p, 'random_seed', 42, 0, 2**32-1))).normal(0, noise, len(t))
    rows = [dict(assay_time_min=float(ti), absorbance=float(yi), expected_absorbance=float(yy), fast_absorbance=float(a), slow_absorbance=float(b), apparent_mg_L=float((yi-baseline)*dilution/slope), expected_mg_L=float((yy-baseline)*dilution/slope), data_kind='SYNTHETIC') for ti, yi, yy, (a,b) in zip(t, measured, y, parts)]
    endpoints = []
    for ti in ENDPOINTS:
        if ti > duration: continue
        yy, _ = response([ti], c, rates, slope, dilution, baseline)
        detected = float((yy[0]-baseline)*dilution/slope)
        endpoints.append(dict(assay_time_min=ti, detected_mg_L=detected, total_minus_detected_mg_L=total-detected, reactive_yet_unresponded_mg_L=sum(c)-detected))
    return dict(kind='SYNTHETIC forward simulation', rows=rows, endpoints=endpoints, eventual_reactive_mg_L=sum(c), assigned_nonreactive_mg_L=non, total_mg_L=total, settings=p, warnings=['Rates are assay-specific apparent parameters; populations are not exact molecular species.','Total-minus-endpoint includes slow reactive silica; it is not a definitive non-reactive fraction.'])

def read_traces(text):
    reader = csv.DictReader(io.StringIO(text.lstrip('\ufeff')))
    if not {'assay_time_min', 'absorbance'} <= set(reader.fieldnames or []):
        raise ValueError('CSV requires assay_time_min,absorbance. Optional sample_id,replicate,sample_age_h and metadata are preserved.')
    groups = {}
    for line, r in enumerate(reader, start=2):
        if not any((v or '').strip() if isinstance(v, str) else v for v in r.values()): continue
        r['_line'] = line
        key = (r.get('sample_id') or 'sample', r.get('replicate') or '1')
        groups.setdefault(key, []).append(r)
    if not 1 <= len(groups) <= 24: raise ValueError('Import 1–24 sample/replicate traces.')
    for key, rows in groups.items():
        for r in rows:
            for field in ('assay_time_min', 'absorbance'):
                try:
                    float(r[field])
                except (TypeError, ValueError):
                    raise ValueError(f'Trace {key[0]}/{key[1]}, row {r["_line"]}: {field} must be a number (received {r[field]!r}).') from None
        t = np.array([float(r['assay_time_min']) for r in rows])
        y = np.array([float(r['absorbance']) for r in rows])
        if not 6 <= len(t) <= 10001 or not np.isfinite(t).all() or not np.isfinite(y).all() or t[0] < 0 or t[-1] > 1440 or np.any(np.diff(t) <= 0):
            raise ValueError(f'{key}: need 6–10001 finite measurements, strictly increasing minutes in [0,1440].')
        for field in ('sample_age_h','wavelength_nm','calibration_id','total_recoverable_mg_L','dilution','data_kind'):
            values = {r.get(field,'') for r in rows}
            if len(values)>1: raise ValueError(f'{key}: {field} must be constant within a trace. Split distinct samples.')
    return groups

def fit_trace(p, raw):
    slope, intercept, dilution = calibration(p)
    t = np.array([float(r['assay_time_min']) for r in raw])
    y = np.array([float(r['absorbance']) for r in raw])
    component_value = number(p, 'components', 2, 1, 2)
    if component_value not in (1,2): raise ValueError('Choose exactly one or two components.')
    n = int(component_value)
    if p.get('mode','fixed') not in ('fixed','variable'): raise ValueError('Rate mode must be fixed or variable.')
    variable = p.get('mode', 'fixed') == 'variable'
    rates = np.array([number(p, 'k_fast', .42, 1e-6, 100), number(p, 'k_slow', .03, 1e-6, 100)][:n])
    low = number(p, 'rate_min', .001, 1e-6, 100)
    high = number(p, 'rate_max', 3, low*1.00001, 100)
    total = p.get('total_recoverable_mg_L')
    total = None if total in (None, '') else number(p, 'total_recoverable_mg_L', lo=0, hi=1e6)
    # Optimize amplitudes in absorbance units. Independent total imposes a hard cap.
    cap = total*slope/dilution if total is not None else max(np.ptp(y), .001)*1000
    if cap == 0: raise ValueError('A zero independent total leaves no reactive populations to fit.')
    scale = max(float(np.ptp(y)), .001)
    def unpack(z): return z[0], z[1:n+1], np.exp(z[n+1:]) if variable else rates
    def predict(z):
        b, amplitudes, k = unpack(z)
        return b + (-np.expm1(-t[:,None]*k)) @ amplitudes
    def objective(z): return float(np.sum(((predict(z)-y)/scale)**2))
    bounds = [(None,None)] + [(0,cap)]*n + ([(math.log(low),math.log(high))]*n if variable else [])
    constraint = {'type':'ineq', 'fun':lambda z: cap-sum(z[1:n+1])}
    starts = [np.clip(rates,low,high)]
    if variable:
        starts += [np.geomspace(a,b,n) for a,b in ((low*2,high/2),(.01,.3),(.05,1.),(.1,2.))]
    fits=[]
    for initial_rates in starts:
        z=np.r_[y[0], np.full(n,min(scale,cap*.8)/n), np.log(np.clip(initial_rates,low,high)) if variable else []]
        opt=minimize(objective,z,method='SLSQP',bounds=bounds,constraints=constraint,options={'ftol':1e-13,'maxiter':2000})
        if opt.success and sum(opt.x[1:n+1])<=cap+1e-7: fits.append(opt)
    if not fits: raise ValueError('Constrained fit did not converge; check calibration, total and rate bounds.')
    opt=min(fits,key=lambda x:x.fun); z=opt.x; b, amplitudes, k=unpack(z)
    pred=predict(z); residual=y-pred; sse=float(residual@residual); dof=len(y)-len(z)
    jac=approx_derivative(predict,z); norms=np.linalg.norm(jac,axis=0)
    singular=np.linalg.svd(jac/np.maximum(norms,1e-30),compute_uv=False)
    condition=float(singular[0]/max(singular[-1],1e-30))
    flags=[]
    if condition>1e5: flags.append('Poor identifiability: near-dependent response components or baseline.')
    if min(k)*t[-1]<1: flags.append('Slow response is incompletely observed; eventual response is extrapolated.')
    if t[0]>0: flags.append('No time-zero measurement; baseline is extrapolated.')
    boundary = min(amplitudes)<scale*1e-5 or (total is not None and cap-sum(amplitudes)<max(1e-8,cap*1e-5))
    if variable and (np.any(k<=low*1.01) or np.any(k>=high*.99)): boundary=True
    if boundary: flags.append('Constraint active: symmetric parameter confidence intervals are unavailable.')
    cov=None
    if dof>0 and condition<=1e5 and not boundary:
        cov=np.linalg.pinv(jac.T@jac,rcond=1e-14)*sse/dof
    se=np.sqrt(np.maximum(0,np.diag(cov))) if cov is not None else None
    critical=float(student_t.ppf(.975,dof)) if dof>0 else None
    if se is not None and any(se[1:n+1]*critical>=amplitudes): flags.append('Component uncertainty includes zero; separate populations are not resolved.')
    if variable and se is not None and np.any(se[n+1:]*critical>=1):
        flags.append('Rate uncertainty is large; separate populations are not resolved.')
    order=np.argsort(-k); components=[]
    for i in order:
        c=float(amplitudes[i]*dilution/slope)
        uncertainty=None if se is None else float(se[i+1]*dilution/slope)
        components.append(dict(population='fast' if n==2 and i==order[0] else 'slow' if n==2 else 'reactive', concentration_mg_L=c, rate_min_inverse=float(k[i]), concentration_se=uncertainty, concentration_ci95=None if uncertainty is None else [max(0,c-critical*uncertainty),c+critical*uncertainty], rate_se=None if se is None or not variable else float(k[i]*se[n+1+i])))
    eventual=float(sum(amplitudes)*dilution/slope)
    detected=float((pred[-1]-b)*dilution/slope)
    endpoints=[]
    for ti in ENDPOINTS:
        if ti<t[0] or ti>t[-1]: continue
        apparent=float((-np.expm1(-ti*k)@amplitudes)*dilution/slope)
        endpoints.append(dict(assay_time_min=ti, detected_mg_L=apparent, total_minus_detected_mg_L=None if total is None else total-apparent))
    sst=float(np.sum((y-y.mean())**2)); count=len(z)
    aic=len(y)*math.log(max(sse/len(y),1e-30))+2*count
    rows=[{**{k:v for k,v in r.items() if k!='_line'},'assay_time_min':float(ti),'absorbance':float(yi),'fitted_absorbance':float(pi),'residual_absorbance':float(ri),'apparent_mg_L':float((yi-b)*dilution/slope)} for r,ti,yi,pi,ri in zip(raw,t,y,pred,residual)]
    return dict(components=components, baseline_absorbance=float(b), sample_baseline_offset=float(b-intercept), rmse=float(np.sqrt(sse/len(y))), mae=float(np.mean(np.abs(residual))), bias=float(np.mean(residual)), r_squared=None if sst==0 else 1-sse/sst, aicc=None if len(y)<=count+1 else aic+2*count*(count+1)/(len(y)-count-1), condition_number=condition, identifiable=condition<=1e5 and not boundary and not any('not resolved' in x for x in flags), rows=rows,endpoints=endpoints, detected_within_window_mg_L=detected, eventual_reactive_mg_L=eventual, total_recoverable_mg_L=total, total_minus_window_mg_L=None if total is None else total-detected, total_minus_eventual_mg_L=None if total is None else total-eventual, warnings=flags+['Uncertainty is local, conditional on exact calibration, rates (fixed mode), dilution and independent total; it excludes assay/model systematic error.','Total-minus-window includes unresponded reactive silica. No definitive invisible fraction from absorbance alone.'])

def fit(p):
    groups=read_traces(p['csv']); results=[]
    for (sample,replicate),raw in groups.items():
        q=dict(p)
        for key in ('total_recoverable_mg_L','dilution'):
            if raw[0].get(key,'')!='': q[key]=float(raw[0][key])
        result=fit_trace(q,raw)
        results.append(dict(sample_id=sample,replicate=replicate,**result))
    summaries=[]
    for sample in dict.fromkeys(r['sample_id'] for r in results):
        values=[r['eventual_reactive_mg_L'] for r in results if r['sample_id']==sample]
        summaries.append(dict(sample_id=sample,n=len(values),mean_eventual_mg_L=float(np.mean(values)),sd_eventual_mg_L=float(np.std(values,ddof=1)) if len(values)>1 else None))
    return dict(kind='Fitted operational parameters',traces=results,replicates=summaries,settings={k:v for k,v in p.items() if k!='csv'})

def fit_calibration(p):
    reader=csv.DictReader(io.StringIO(str(p.get('csv','')).lstrip('\ufeff')))
    if not {'standard_mg_L','absorbance'} <= set(reader.fieldnames or []):
        raise ValueError('Calibration CSV needs the headers standard_mg_L,absorbance.')
    unit=check_unit(p.get('standard_unit','mg/L SiO2'))
    if unit=='mmol/L': raise ValueError('Enter calibration standards in mg/L as SiO\u2082 or mg/L as Si.')
    rows=[r for r in reader if any((v or '').strip() for v in r.values() if isinstance(v,str))]
    x=[];y=[]
    for line,r in enumerate(rows,start=2):
        try: x.append(to_sio2(float(r['standard_mg_L']),unit)); y.append(float(r['absorbance']))
        except (TypeError,ValueError): raise ValueError(f'Calibration row {line}: standard_mg_L and absorbance must be numbers.') from None
    x=np.array(x); y=np.array(y)
    if len(x)<3 or len(x)>2000 or not np.isfinite(x).all() or not np.isfinite(y).all() or np.any(x<0) or len(set(x))<2:
        raise ValueError('Calibration requires at least 3 finite standards at 2 distinct nonnegative assay concentrations.')
    design=np.c_[x,np.ones(len(x))]; coef=np.linalg.lstsq(design,y,rcond=None)[0]
    if coef[0]<=0: raise ValueError('Calibration slope must be positive.')
    residual=y-design@coef; cov=np.linalg.inv(design.T@design)*float(residual@residual)/(len(x)-2)
    return dict(slope=float(coef[0]),intercept=float(coef[1]),slope_se=float(np.sqrt(cov[0,0])),intercept_se=float(np.sqrt(cov[1,1])),rmse=float(np.sqrt(np.mean(residual**2))),range_mg_L=[float(min(x)),float(max(x))],calibration_id=str(p.get('calibration_id','unnamed')),rows=rows,standard_unit_entered=unit,units='Absorbance per mg/L as SiO2 in final assay mixture (standards converted from '+unit+')',warning='Use standards with complete color development and matching reagent, wavelength and optical path. Calibration uncertainty is not propagated into kinetic fits.')

def equivalent_fits(p):
    """Which two-component (amount, rate) combinations fit one trace about equally well?

    Profile approach: each rate is fixed in turn on a fine log grid and the other rate is
    optimised continuously. For any rate pair the model is linear in baseline and
    amplitudes, so the best non-negative amplitudes are found exactly (bounded linear
    least squares). Profile points whose SSE stays below an approximate joint 95% threshold
        SSE <= SSE_min * (1 + p/(n-p) * F(0.95; p, n-p)),  p = 5 parameters,
    are reported as practically equivalent. The F threshold is the standard
    linearised approximation for nonlinear least squares; it is a diagnostic, not an
    exact confidence region. The independent-total cap is NOT applied here.
    """
    slope, intercept, dilution = calibration(p)
    groups = read_traces(p['csv'])
    keys = list(groups)
    want = (p.get('sample_id'), p.get('replicate'))
    key = want if want in groups else keys[0]
    raw = groups[key]
    t = np.array([float(r['assay_time_min']) for r in raw]); y = np.array([float(r['absorbance']) for r in raw])
    n = len(t)
    if n < 8: raise ValueError('Equivalent-fit analysis needs at least 8 measurements.')
    lo = number(p, 'rate_min', .001, 1e-6, 100); hi = number(p, 'rate_max', 3, lo * 1.00001, 100)
    m = int(number(p, 'grid', 160, 20, 400))
    grid = np.geomspace(lo, hi, m)
    to_mg = dilution / slope

    def solve(rates):
        X = np.c_[np.ones(n), -np.expm1(-t[:, None] * np.asarray(rates)[None, :])]
        res = lsq_linear(X, y, bounds=([-np.inf] + [0] * len(rates), [np.inf] * (len(rates) + 1)), method='bvls')
        return float(np.sum((X @ res.x - y) ** 2)), res.x
    one = min((solve([k]) + (k,) for k in grid), key=lambda z: z[0])
    one_ref = minimize_scalar(lambda z: solve([math.exp(z)])[0], bounds=(math.log(lo), math.log(hi)), method='bounded', options=dict(xatol=1e-7))
    if one_ref.fun < one[0]:
        k1 = math.exp(one_ref.x); one = solve([k1]) + (k1,)
    pts = []
    def best_partner(fixed, slow_fixed):
        # Profile: hold one rate fixed and optimise the other continuously.
        a, b = (math.log(fixed), math.log(hi)) if slow_fixed else (math.log(lo), math.log(fixed))
        if b - a < 1e-9: return None
        f = (lambda z: solve([math.exp(z), fixed])[0]) if slow_fixed else (lambda z: solve([fixed, math.exp(z)])[0])
        r = minimize_scalar(f, bounds=(a + 1e-9, b - 1e-9), method='bounded', options=dict(xatol=1e-7))
        kf, ks = (math.exp(r.x), fixed) if slow_fixed else (fixed, math.exp(r.x))
        sse, x = solve([kf, ks])
        return (sse, kf, ks, x)
    for k in grid:
        for z in (best_partner(k, True), best_partner(k, False)):
            if z is not None: pts.append(z)
    best = min(pts, key=lambda z: z[0])
    def prof(z):
        kf, ks = np.exp(z)
        if not (lo <= ks < kf <= hi): return 1e300
        return solve([kf, ks])[0]
    ref = minimize(prof, np.log([best[1], best[2]]), method='Nelder-Mead', options=dict(xatol=1e-7, fatol=1e-20, maxiter=4000))
    if ref.fun < best[0]:
        kf, ks = np.exp(ref.x); sse, x = solve([kf, ks]); best = (sse, kf, ks, x); pts.append(best)
    params = 5
    if n <= params: raise ValueError('Too few measurements for a two-component analysis.')
    threshold = best[0] * (1 + params / (n - params) * float(f_dist.ppf(.95, params, n - params)))
    ok = [z for z in pts if z[0] <= threshold]
    def row(z):
        sse, kf, ks, x = z
        return dict(k_fast=float(kf), k_slow=float(ks), fast_mg_L=float(x[1] * to_mg), slow_mg_L=float(x[2] * to_mg),
                    eventual_mg_L=float((x[1] + x[2]) * to_mg), baseline=float(x[0]), rmse=float(math.sqrt(sse / n)))
    rows = [row(z) for z in ok]
    span = lambda k: [min(r[k] for r in rows), max(r[k] for r in rows)]
    examples = sorted({id(z): z for z in (min(ok, key=lambda z: z[3][2]), max(ok, key=lambda z: z[3][2]),
                                          min(ok, key=lambda z: z[2]), max(ok, key=lambda z: z[2]), best)}.values(), key=lambda z: z[0])
    # Nested comparison: does the second exponential reduce SSE more than noise would?
    f_stat = ((one[0] - best[0]) / 2) / (best[0] / (n - params)) if best[0] > 0 else math.inf
    p_two = float(f_dist.sf(f_stat, 2, n - params)) if math.isfinite(f_stat) else 0.
    notes = ['Every listed combination reproduces the curve within the approximate 95% threshold: the data cannot choose between them.',
             'A better two-component fit shows the curve is not a single exponential; it does not prove two physical species.',
             'Ranges are limited by the rate grid bounds; a range touching a bound may extend further.',
             'Independent-total constraint is not applied in this diagnostic.']
    if math.sqrt(best[0] / n) < 1e-5:
        notes.append('Residuals are essentially zero (noise-free synthetic curve). Real measurements contain noise, '
                     'which widens the set of equivalent fits; add realistic noise before drawing conclusions.')
    hit = [r for r in rows if r['k_slow'] <= grid[0] * 1.0001 or r['k_fast'] >= grid[-1] * .9999]
    if hit: notes.append('Some equivalent fits sit on a grid bound: widen the rate bounds to see the full range.')
    return dict(kind='Equivalent-fit (identifiability) analysis', sample_id=key[0], replicate=key[1], n=n,
                best=row(best), threshold_rmse=math.sqrt(threshold / n), equivalent_count=len(rows), grid_pairs=len(pts), method='profile: each rate fixed on a log grid, the other rate optimised continuously',
                ranges=dict(k_fast=span('k_fast'), k_slow=span('k_slow'), fast_mg_L=span('fast_mg_L'),
                            slow_mg_L=span('slow_mg_L'), eventual_mg_L=span('eventual_mg_L')),
                examples=[row(z) for z in examples], points=rows[:1500],
                one_component=dict(k=float(one[2]), rmse=math.sqrt(one[0] / n), eventual_mg_L=float(one[1][1] * to_mg)),
                second_component_p_value=p_two, notes=notes)
