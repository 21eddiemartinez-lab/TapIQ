"""Silica screening model v0.1. See README.md for equations, limitations and sources."""
import argparse, csv, math
from dataclasses import dataclass

MW = 60.0843  # mg/mmol SiO2
R = 8.314462618 # J/mol/K
EA = 29870.0

@dataclass(frozen=True)
class Water:
    feed: float = 30.0  # mg/L as SiO2, monomeric pool only
    recovery: float = 80.0 # percent
    ph: float = 7.0 # concentrate pH, not feed pH
    temp: float = 25.0
    ionic: float = 0.1 # mol/kg, concentrate
    cp: float = 1.0 # supplied surface enrichment multiplier; 1 = bulk
    pka: float = 9.85 # 25 C approximation
    pkw: float = 14.0 # 25 C approximation

    def __post_init__(self):
        if not all(math.isfinite(x) for x in vars(self).values()):
            raise ValueError('All inputs must be finite.')
        if self.feed < 0 or not 0 <= self.recovery < 100 or not 0 < self.ionic or self.cp < 1:
            raise ValueError('Feed >= 0, recovery in [0,100), ionic strength > 0, CP >= 1 required.')
        if not 0 <= self.ph <= 14 or not 0 <= self.temp <= 80:
            raise ValueError('Screening implementation requires pH 0–14 and temperature 0–80 C.')


def equilibrium_neutral(temp):
    t = temp + 273.15
    return 1000 * MW * 10**(-8.476 - 485.24/t - 2.268e-6*t*t + 3.068*math.log10(t))


def evaluate(w):
    bulk = w.feed / (1-w.recovery/100)
    c = bulk*w.cp
    alpha = 1/(1+10**(w.ph-w.pka))
    eq = equilibrium_neutral(w.temp)
    excess = max(0.0, (alpha*c-eq)/MW) # approximate mmol/kg
    # Scott corrected scaling, normalized to pH7, 25 C, I=0.1 mol/kg.
    # No absolute k4 or surface area used.
    krel = math.exp(-EA/R*(1/(w.temp+273.15)-1/298.15)) * 10**(.8*((w.ph-w.pkw)-(7-14))) * (w.ionic/.1)**.65
    ref_excess = (200/(1+10**(7-9.85))-equilibrium_neutral(25))/MW
    return dict(bulk_mg_L=bulk, evaluated_mg_L=c, neutral_fraction=alpha,
                neutral_eq_mg_L=eq, monomer_eq_mg_L=eq/alpha,
                saturation_ratio=alpha*c/eq, excess_neutral_mmol_kg=excess,
                relative_k=krel, relative_initial_rate=krel*(excess/ref_excess)**4)


def curve(w, kref, times):
    """Optional constant-surface-area empirical model; kref must be calibrated.
    Units kref=(mg/L)^-3 h^-1 at reference pH7, 25 C, I=.1, for neutral excess.
    The result is a closed parcel at fixed chemistry, NOT RO time evolution.
    """
    if not math.isfinite(kref) or kref < 0: raise ValueError('kref must be finite and nonnegative')
    a=evaluate(w); c0=a['evaluated_mg_L']; ceq=a['monomer_eq_mg_L']; alpha=a['neutral_fraction']
    delta=max(0,c0-ceq)
    k=kref*a['relative_k']*alpha**4
    for t in times:
        if t<0 or not math.isfinite(t): raise ValueError('Nonnegative finite times only')
        c=c0 if delta==0 else ceq+delta/(1+3*k*t*delta**3)**(1/3)
        yield dict(time_h=t, monomer_mg_L=c, transformed_mg_L=max(0,c0-c))


def warnings(w):
    if not (23<=w.temp<=80 and 2.48<=w.ph<=9.65 and .01<=w.ionic<=.53):
        yield 'Outside Scott et al. reported temperature/pH/ionic strength range.'
    if w.temp!=25: yield 'pKa and pKw default to 25 C; supply temperature-appropriate values for improved comparisons.'
    if w.ionic>.1: yield 'Ideal speciation and mg/L≈mg/kg approximation increasingly uncertain at higher salinity.'
    if w.ph>9.65: yield 'High pH: higher dissociation and nonideal activity effects not included.'
    if not 2 <= evaluate(w)['excess_neutral_mmol_kg'] <= 8: yield 'Neutral excess outside 2–8 mmol/kg range of strongest reported fourth-order support.'
    if w.cp!=1: yield 'CP is an assumed enrichment scenario, not a calculated membrane deposition model.'


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name, default in vars(Water()).items(): p.add_argument('--'+name, type=float, default=default)
    p.add_argument('--kref',type=float,help='Optional independently fitted effective coefficient; no default.')
    p.add_argument('--csv',help='Optional path for time curve CSV; requires --kref')
    args=p.parse_args(); w=Water(**{k:getattr(args,k) for k in vars(Water())})
    for k,v in evaluate(w).items(): print(f'{k:28s} {v:.6g}')
    print('Relative rate reference: 200 mg/L monomeric silica, pH 7, 25 C, I=0.1 mol/kg, equal reactive area.')
    print('Screening only: no metal, antiscalant, deposition, or absolute time predictions.')
    for x in warnings(w): print('WARNING:',x)
    if args.csv and args.kref is None: p.error('--csv requires --kref')
    if args.kref is not None:
        rows=list(curve(w,args.kref,[0,.25,.5,1,2,4,8,24,48]))
        if args.csv:
            with open(args.csv,'w',newline='') as f:
                writer=csv.DictWriter(f,fieldnames=rows[0].keys());writer.writeheader();writer.writerows(rows)
        else:
            for x in rows: print(x)

if __name__=='__main__': main()
