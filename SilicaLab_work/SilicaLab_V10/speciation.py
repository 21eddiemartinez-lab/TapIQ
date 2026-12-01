"""Restricted aqueous equilibrium at 25 C; independent of legacy kinetics.
Jiji & Labbez (2025), DOI 10.5281/zenodo.17791184, deprotonation parameters;
neutral oligomer logK from exact archived oligomerization_constant.dat.
No solid-phase kinetics, metal complexes or species above DP4.
"""
import math
from scipy.optimize import brentq
from silica_model import MW, equilibrium_neutral, evaluate
# n, neutral overall logK, sequential pK0,A,B,C,D, minimum I (M)
# Higher charge steps omitted where data unavailable; at pH <=9.65 negligible.
FAMILIES = {
 'monomer': (1,0.,[(9.834875,-.046784,.011149,-.019382,.004920,.0001),(13.333654,-.291882,-.350172,-.114746,.019896,.0001)]),
 'dimer': (2,1.30,[(9.415467,-.020488,-.020965,-.060731,.017475,.0001),(11.054338,-.166750,-.296268,-.126606,.019549,.0001),(13.962675,-.971744,.102569,-.698269,.168685,.0001),(14.398265,3.009769,-1.895454,.371844,-.098786,.6)]),
 'linear_trimer': (3,3.6200,[(9.111659,.021199,-.077860,-.004644,.001153,.0001),(10.377885,-.062058,-.237690,-.192548,.041681,.0001),(11.863062,-.631601,.012701,-.596875,.137883,.0001),(14.175267,-1.114684,.296156,-1.010860,.233072,.01),(14.945320,-.155789,-.170799,-.879450,.191422,.08)]),
 'cyclic_trimer': (3,3.7900,[(9.355860,-.016720,-.037002,-.021008,.002237,.0001),(10.864854,-.097156,-.318982,-.084613,.003929,.0001),(12.378058,-.660228,-.015673,-.565719,.128560,.0001),(14.611966,-.025336,-.597899,-.344827,.062093,.06)]),
 'cyclic_tetramer': (4,5.5130,[(9.076554,.024554,-.063672,-.009819,.002192,.0001),(10.410685,-.055956,-.265626,-.158237,.029607,.0001),(11.747839,-.512218,-.048091,-.549896,.124756,.0001),(13.073216,-1.521286,.797568,-1.444228,.355884,.0001),(14.837663,.087392,-.487983,-.629995,.124186,.08),(15.300123,3.044248,-2.329675,.550121,-.197977,.6)])
}

def charge_weights(params,ph,I):
    s=math.sqrt(I); a=[1.]
    # Effective K is activity-based; approximate interspecies activity with Davies.
    loggamma=lambda z:-.509*z*z*(s/(1+s)-.3*I)
    for j,(p0,A,B,C,D,imin) in enumerate(params,1):
        if I<imin: break # no bridging unavailable step
        pk=p0+A*s/(1+s)+B*I+C*I**2+D*I**3
        a.append(a[-1]*10**(ph-pk+loggamma(j-1)-loggamma(j)))
    return a

def equilibrium(total,ph,I,solid=False,offset=0.):
    """mg/L as SiO2; I mol/L. Offset is an illustrative sensitivity of oligomer logK only."""
    if not all(math.isfinite(v) for v in (total,ph,I,offset)) or not(0<=total<=2000 and 2.48<=ph<=9.65 and .001<=I<=.5 and abs(offset)<=1):
        raise ValueError('Restricted model: total 0–2000 mg/L, pH 2.48–9.65, I 0.001–0.5 M.')
    factors={k:(n,10**(lk+(offset if n>1 else 0)),charge_weights(p,ph,I)) for k,(n,lk,p) in FAMILIES.items()}
    def species(x):
        return [dict(family=k,degree=n,charge=-j,molecule_mol_L=K*x**n*v,silica_mg_L=n*MW*1000*K*x**n*v) for k,(n,K,ws) in factors.items() for j,v in enumerate(ws)]
    def mass(x): return sum(r['silica_mg_L'] for r in species(x))
    x=0. if total==0 else brentq(lambda x:mass(x)-total,0,total/(1000*MW),xtol=1e-15)
    neutral_eq=equilibrium_neutral(25)/(MW*1000)
    if solid: x=min(x,neutral_eq)
    rows=species(x); dissolved=sum(r['silica_mg_L'] for r in rows); other=max(0,total-dissolved) if solid else 0.
    groups={k:sum(r['silica_mg_L'] for r in rows if r['family']==k) for k in factors}
    groups['solid_equilibrium_excess']=other
    return dict(total_mg_L=total,dissolved_mg_L=dissolved,neutral_monomer_mg_L=x*MW*1000,monomer_mg_L=groups['monomer'],oligomer_mg_L=sum(groups[k] for k in factors if k!='monomer'),saturation_ratio=x/neutral_eq,groups=groups,rows=rows,mass_error_mg_L=total-dissolved-other,solid_equilibrium_excess_mg_L=other)

def speciation(w):
    if abs(w.temp-25)>1e-8: return dict(available=False,reason='Oligomer database is at 25°C; no temperature extrapolation implemented.')
    # Bulk only, CP is a separate enrichment assumption in legacy model.
    total=evaluate(w)['bulk_mg_L']; I=w.ionic
    if I>.5:return dict(available=False,reason='Restricted Davies activity approximation: ionic strength must be ≤0.5 mol/kg.')
    a=equilibrium(total,w.ph,I); b=equilibrium(total,w.ph,I,True)
    # +/- 0.1 logK is a sensitivity scenario, not a calibrated uncertainty interval.
    vals=[equilibrium(total,w.ph,I,offset=x)['oligomer_mg_L'] for x in (-.1,0,.1)]
    return dict(available=True,aqueous=a,solid=b,oligomer_sensitivity=[min(vals),max(vals)],notes=['Independent 25°C, fixed-pH sodium-salt equilibrium scenario; treats input bulk silica as total Si in the restricted molecular pool, not measured monomer.','Metastable molecular equilibrium suppresses solids. Solid-allowed equilibrium caps neutral monomer at inherited amorphous silica solubility; neither scenario has a time scale.','Neutral logK: dimer 1.3000, linear trimer 3.6200, cyclic trimer 3.7900, cyclic tetramer 5.5130; exact oligomerization_constant.dat, Jiji and Labbez Zenodo v1. Source files and checksums preserved under sources/.','Effective pKa parameters from Jiji & Labbez 2025; ionic strength in mol/kg approximated as mol/L; Davies charge activity correction at 25°C (pH interpreted as activity); ideal neutral species/water activity assumed. This is not a full PHREEQC calculation.','Species >DP4, metals and pre-existing colloids excluded. No direct relationship to molybdate fast/slow fractions. Sensitivity ±0.1 logK is illustrative.'])
