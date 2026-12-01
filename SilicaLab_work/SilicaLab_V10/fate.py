"""Silica fate workflow: starting water -> aging over time -> what an assay could read.

This module adds NO new physics. It wraps the inherited Scott-type bulk kinetic
model (kinetics.simulate, unchanged) and makes explicit:
  * which concentration basis is used (internally mg/L as SiO2; see units.py),
  * the difference between total silica and initially reactive silica,
  * mass accounting of every pool at every aging time,
  * which outputs are predicted, inferred, assumed, or unavailable,
  * how close the requested conditions are to the literature benchmark runs.

Two clocks are kept separate everywhere:
  aging_time_h    hours the water sits (bulk polymerization; kinetics.simulate)
  assay_time_min  minutes after molybdate reagent is added (color development)
"""
import csv
import io
import json
import math
from pathlib import Path

import numpy as np

from units import to_sio2, from_sio2, check_unit, UNITS, LABELS
from silica_model import Water, evaluate
from kinetics import simulate
from speciation import equilibrium

ROOT = Path(__file__).resolve().parent
ASSAY_ENDPOINTS_MIN = (1, 2, 5, 10, 15, 20, 30)
AGING_CHECKPOINTS_H = (1/60, 5/60, 15/60, .5, 1, 2, 4, 8, 24, 48, 72, 168, 336, 720)
# Published conditions of the Scott et al. data set used to build the bulk model.
SCOTT_RANGE = dict(temp=(23, 80), ph=(2.48, 9.65), ionic=(.01, .53))
_BENCH = None


def num(p, key, label, default=None, lo=-math.inf, hi=math.inf, required=True):
    """Parse one numeric input with a message a beginner can act on."""
    v = p.get(key, default)
    if v is None or (isinstance(v, str) and v.strip() == ''):
        if required:
            raise ValueError(f'{label} is required.')
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        raise ValueError(f'{label} must be a number (received {v!r}).') from None
    if not math.isfinite(x) or not lo <= x <= hi:
        raise ValueError(f'{label} must be between {lo:g} and {hi:g} (received {x:g}).')
    return x


def starting_water(p):
    """Validate and normalise the user's starting water. Returns dict in mg/L as SiO2."""
    unit = check_unit(p.get('unit', 'mg/L SiO2'))
    total_in = num(p, 'total', 'Starting total silica', lo=0)
    total = to_sio2(total_in, unit)
    if total <= 0:
        raise ValueError('Starting total silica must be greater than zero.')
    r_in = num(p, 'initial_reactive', 'Initial reactive silica', lo=0, required=False)
    reactive_assumed = r_in is None
    reactive = total if reactive_assumed else to_sio2(r_in, unit)
    if reactive > total * (1 + 1e-9) + 1e-9:
        raise ValueError('Initial reactive silica cannot be larger than total silica '
                         f'({from_sio2(reactive, unit):g} > {total_in:g} {LABELS[unit]}).')
    reactive = min(reactive, total)
    if reactive > 2000:
        raise ValueError('Initial reactive silica above 2000 mg/L as SiO₂ is outside this application.')
    return dict(
        unit=unit, total=total, reactive=reactive, reactive_assumed=reactive_assumed,
        preexisting_nonreactive=total - reactive,
        ph=num(p, 'ph', 'pH', 7, 2.48, 9.65),
        temp=num(p, 'temp', 'Temperature (°C)', 25, 0, 80),
        ionic=num(p, 'ionic', 'Ionic strength (mol/kg)', .1, .001, 1),
        hours=num(p, 'hours', 'Aging duration (hours)', 24, .001, 720),
        seed=num(p, 'seed', 'Effective seed offset (mg/L)', .1, .0001, 100),
        mult=num(p, 'mult', 'Rate multiplier', 1, .0001, 100),
    )


def model_water(s):
    return Water(feed=s['reactive'], recovery=0, ph=s['ph'], temp=s['temp'], ionic=s['ionic'], cp=1)


def seed_values(seed):
    return sorted({max(.0001, seed / 10), seed, min(100., seed * 10)})


def aging_grid(h):
    pts = {0., float(h), *[t for t in AGING_CHECKPOINTS_H if t < h]}
    pts |= set(np.linspace(0, h, 161).tolist())
    pts |= set(np.geomspace(max(h * 1e-5, 1e-5), h, 120).tolist())
    return sorted(pts)


def benchmark():
    global _BENCH
    if _BENCH is None:
        _BENCH = json.loads((ROOT / 'benchmark_v09.json').read_text(encoding='utf-8'))
    return _BENCH


def support(s, metrics):
    """Plain checks of where these conditions sit relative to the evidence. Not a score."""
    runs = benchmark()['runs']
    init = [r['initial_mg_kg'] for r in runs]
    lo_c, hi_c = min(init), max(init)
    checks = []

    def add(name, ok, detail):
        checks.append(dict(check=name, within=ok, detail=detail))
    for key, label in (('temp', 'Temperature'), ('ph', 'pH'), ('ionic', 'Ionic strength')):
        a, b = SCOTT_RANGE[key]
        add(f'{label} inside published data range', a <= s[key] <= b,
            f'Published range {a:g}–{b:g}; entered {s[key]:g}.')
    add('Starting reactive silica inside benchmark concentration range',
        lo_c * .95 <= s['reactive'] <= hi_c * 1.05,
        f'Benchmark runs start at {lo_c:.0f}–{hi_c:.0f} mg/kg as SiO₂; entered {s["reactive"]:.0f} mg/L as SiO₂. '
        'Below this range the predicted onset of conversion is an extrapolation.')
    if metrics['saturation_ratio'] > 1:
        ex = metrics['excess_neutral_mmol_kg']
        add('Supersaturation inside strongest-supported fourth-order range', 2 <= ex <= 8,
            f'Neutral-silica excess {ex:.2f} mmol/kg; strongest support 2–8 mmol/kg.')
    add('Temperature-dependent acid constants', abs(s['temp'] - 25) < 1e-9,
        'pKa 9.85 and pKw 14.0 are fixed 25 °C values; at other temperatures speciation is approximate.')
    near = [r for r in runs if abs(r['temp_C'] - s['temp']) <= 5 and abs(r['pH'] - s['ph']) <= .6]
    neighbours = [dict(run_id=r['run_id'], temp_C=r['temp_C'], pH=r['pH'], ionic_mol_kg=r['ionic_mol_kg'],
                       initial_mg_kg=r['initial_mg_kg'], duration_h=r['rows'][-1]['time_h'],
                       rmse_mg_kg=r['rmse'], bias_mg_kg=r['bias'], split=r['split']) for r in near]
    add('Literature runs at similar temperature and pH', bool(near),
        f'{len(near)} benchmark run(s) within ±5 °C and ±0.6 pH units.' if near else
        'No benchmark run within ±5 °C and ±0.6 pH units: no direct literature check exists for these conditions.')
    return checks, neighbours


def availability(s):
    """What each requested silica category is, in this application."""
    snapshot = None
    if abs(s['temp'] - 25) < 1e-9 and s['ionic'] <= .5 and s['reactive'] > 0:
        eq = equilibrium(s['reactive'], s['ph'], s['ionic'])
        snapshot = dict(dissolved_mg_L=eq['dissolved_mg_L'], monomer_mg_L=eq['monomer_mg_L'],
                        oligomer_mg_L=eq['oligomer_mg_L'],
                        oligomer_percent=100 * eq['oligomer_mg_L'] / eq['dissolved_mg_L'])
    return snapshot, [
        dict(category='Total silica', status='input',
             basis='You entered it. Conserved at every aging time (closed bottle, nothing added or removed).'),
        dict(category='Dissolved reactive silica (monomer-like)', status='predicted',
             basis='Bulk kinetic model (Scott et al. 2024 form), compared against published "SiO₂(mono)" '
                   'molybdate measurements. This is the only time-resolved prediction.'),
        dict(category='Small dissolved oligomers (dimer–tetramer) over time', status='unavailable',
             basis='No supported rate data are implemented. A 25 °C equilibrium snapshot (Jiji & Labbez 2025) is '
                   'shown when available; it has no time scale and is not a measurement.'),
        dict(category='Converted (polymerized / colloidal) silica', status='inferred',
             basis='Mass balance: starting reactive − remaining reactive. The model attributes this to growing '
                   'nanocolloids; particle size, number and settling are not predicted.'),
        dict(category='Pre-existing non-reactive silica', status='input' if not s['reactive_assumed'] else 'assumed zero',
             basis='Total − initial reactive. Only known if you supply a measured initial reactive value. '
                   'Its surface may speed conversion; that effect is not modeled.'),
        dict(category='Deposits on surfaces or membranes', status='not modeled',
             basis='Closed bulk-water model only. No deposition, membrane, metal or antiscalant physics.'),
    ]


def predict(p):
    s = starting_water(p)
    w = model_water(s)
    metrics = evaluate(w)
    times = aging_grid(s['hours'])
    seeds = seed_values(s['seed'])
    runs = {sd: simulate(w, times, sd, s['mult']) for sd in seeds}
    central = runs[s['seed']]
    rows = []
    for i, r in enumerate(central):
        vals = [runs[sd][i]['reactive_mg_L'] for sd in seeds]
        reactive = r['reactive_mg_L']
        converted = s['reactive'] - reactive
        rows.append(dict(
            aging_time_h=r['time_h'], total_mg_L=s['total'], reactive_mg_L=reactive,
            reactive_low_mg_L=min(vals), reactive_high_mg_L=max(vals), converted_mg_L=converted,
            converted_low_mg_L=s['reactive'] - max(vals), converted_high_mg_L=s['reactive'] - min(vals),
            preexisting_nonreactive_mg_L=s['preexisting_nonreactive'],
            solubility_mg_L=metrics['monomer_eq_mg_L'],
            mass_balance_error_mg_L=s['total'] - reactive - converted - s['preexisting_nonreactive'],
            checkpoint=r['time_h'] in AGING_CHECKPOINTS_H or r['time_h'] in (0., s['hours'])))
    end = rows[-1]

    def time_to(frac):
        target = s['reactive'] - frac * s['reactive']
        for a, b in zip(rows, rows[1:]):
            if b['reactive_mg_L'] <= target < a['reactive_mg_L']:
                return float(np.interp(target, [b['reactive_mg_L'], a['reactive_mg_L']], [b['aging_time_h'], a['aging_time_h']]))
        return None
    checks, neighbours = support(s, metrics)
    snapshot, categories = availability(s)
    sat = metrics['saturation_ratio']
    u, lab = s['unit'], LABELS[s['unit']]

    def show(x):
        return f'{from_sio2(x, u):.3g}'
    later = None
    if sat <= 1:
        headline = (f'Below amorphous-silica solubility (about {show(metrics["monomer_eq_mg_L"])} {lab} reactive silica at '
                    f'{s["temp"]:g} °C, pH {s["ph"]:g}). The model predicts no conversion: the reactive silica stays dissolved. '
                    'Other solids (e.g. metal silicates) are not modeled.')
    else:
        loss = 100 * end['converted_mg_L'] / s['reactive']
        band = (f'Across the seed assumption range the end value is {show(end["reactive_low_mg_L"])}–'
                f'{show(end["reactive_high_mg_L"])} {lab}.')
        if loss < 1:
            ext = simulate(w, aging_grid(720), s['seed'], s['mult'])
            target = .9 * s['reactive']
            later = next((r['time_h'] for r in ext if r['reactive_mg_L'] <= target), None)
            when = (f'If aging continued, the model predicts 10% conversion after about {later:.3g} h.' if later else
                    'Even after 720 h the model predicts less than 10% conversion.')
            headline = (f'Supersaturated (saturation ratio {sat:.2f}), but over {s["hours"]:g} h the model predicts reactive silica '
                        f'stays essentially unchanged at about {show(end["reactive_mg_L"])} {lab} (<1% converted). '
                        f'Supersaturated silica often has a slow start ("induction period"). {when} {band}')
        else:
            headline = (f'Supersaturated (saturation ratio {sat:.2f}). Over {s["hours"]:g} h the model predicts reactive silica '
                        f'falls from {show(s["reactive"])} to about {show(end["reactive_mg_L"])} {lab} ({loss:.0f}% converted). {band}')
    warnings = []
    if s['reactive_assumed']:
        warnings.append('Initial reactive silica was not supplied, so ALL starting silica is assumed to be dissolved and reactive '
                        '(e.g. freshly prepared from a monomeric source). If your water already contains colloids, measure '
                        'reactive silica at time zero and enter it.')
    if s['preexisting_nonreactive'] > 0:
        warnings.append('Pre-existing non-reactive silica is carried as a constant. Its surface could accelerate conversion; '
                        'that is not modeled, so conversion may be under-predicted.')
    if not all(c['within'] for c in checks):
        warnings.append('Some conditions are outside the evidence base (see support checks). Treat the curve as an extrapolation.')
    warnings.append('The seed range (assumed seed ÷10 and ×10) shows sensitivity to one unmeasured assumption. '
                    'It is not a confidence interval and excludes model-form error.')
    return dict(
        kind='Model prediction (bulk kinetics, literature-benchmarked, not validated in your laboratory)',
        start=s, display_unit=s['unit'], display_label=LABELS[s['unit']], factor_from_sio2=1 / UNITS[s['unit']],
        metrics=dict(solubility_mg_L=metrics['monomer_eq_mg_L'], saturation_ratio=sat,
                     neutral_fraction=metrics['neutral_fraction'],
                     excess_neutral_mmol_kg=metrics['excess_neutral_mmol_kg'],
                     time_to_10pct_h=time_to(.1), time_to_50pct_h=time_to(.5), extended_time_to_10pct_h=later),
        headline=headline, rows=rows, seeds=seeds, checks=checks, neighbours=neighbours,
        categories=categories, oligomer_equilibrium_snapshot=snapshot, warnings=warnings)


def assay_view(p):
    """Bounds on what a molybdate assay could read for water aged `aging_time_h` hours.

    Supported: the model's reactive silica responds with the user's rate k_reactive.
    Unknown: how fast converted / pre-existing non-reactive silica responds.
      lower bound - it gives no colour within the assay window
      upper bound - it gives full colour immediately
    An optional user-assumed rate gives one labelled scenario inside the band.
    """
    s = starting_water(p)
    age = num(p, 'aging_time_h', 'Aging time to test (hours)', s['hours'], 0, s['hours'])
    k = num(p, 'k_reactive', 'Assay response rate of reactive silica (min⁻¹)', None, 1e-4, 100)
    source = p.get('rate_source', 'illustrative')
    if source not in ('illustrative', 'calibrated'):
        raise ValueError('Rate source must be "illustrative" or "calibrated".')
    k_other = num(p, 'k_other', 'Assumed response rate of converted silica (min⁻¹)', None, 1e-6, 100, required=False)
    duration = num(p, 'assay_duration_min', 'Assay development time (minutes)', 30, .5, 240)
    w = model_water(s)
    R = simulate(w, [0., age], s['seed'], s['mult'])[-1]['reactive_mg_L'] if age > 0 else s['reactive']
    C = s['reactive'] - R
    P = s['preexisting_nonreactive']
    other = C + P
    t = sorted(set(np.linspace(0, duration, 241).tolist()) | {float(e) for e in ASSAY_ENDPOINTS_MIN if e <= duration})
    rows = []
    for ti in t:
        lower = R * -math.expm1(-k * ti)
        row = dict(assay_time_min=ti, aging_time_h=age, reactive_response_mg_L=lower,
                   lower_bound_mg_L=lower, upper_bound_mg_L=lower + other)
        if k_other is not None:
            row['assumed_scenario_mg_L'] = lower + other * -math.expm1(-k_other * ti)
        rows.append(row)
    endpoints = [r for r in rows if r['assay_time_min'] in ASSAY_ENDPOINTS_MIN]
    notes = [
        'Assay minutes are a different clock from aging hours: this whole curve describes ONE sample taken at the selected aging time.',
        'The reactive amount is a model prediction. Its colour curve uses the rate you entered, assumed equal for all reactive silica.',
        'The shaded band is the range of possible readings because the assay response of converted silica is not known. '
        'A reading inside the band cannot by itself tell you how much silica is particulate.',
        'Concentration-equivalent readings assume a correct calibration slope, blank and dilution.',
    ]
    if source == 'illustrative':
        notes.append('The reactive-silica rate is an ILLUSTRATIVE value, not calibrated for your reagent, wavelength or matrix. '
                     'Apparent rates are method-specific (e.g. 0.42 min⁻¹ in Belton et al. 2010 applies to their conditions).')
    if k_other is not None:
        notes.append('The dashed scenario uses a rate YOU ASSUMED for converted silica. It is not predicted by the model.')
    return dict(kind='Assay reading bounds (model prediction + explicit assumptions)', aging_time_h=age,
                reactive_mg_L=R, converted_mg_L=C, preexisting_nonreactive_mg_L=P, total_mg_L=s['total'],
                k_reactive=k, rate_source=source, k_other=k_other, rows=rows, endpoints=endpoints,
                display_unit=s['unit'], display_label=LABELS[s['unit']], factor_from_sio2=1 / UNITS[s['unit']], notes=notes)


def compare(p):
    """Compare the prediction for the defined starting water with measured reactive silica."""
    s = starting_water(p)
    munit = check_unit(p.get('measured_unit', s['unit']))
    text = str(p.get('csv', '')).lstrip('﻿')
    reader = csv.DictReader(io.StringIO(text))
    fields = reader.fieldnames or []
    if not {'aging_time_h', 'measured_reactive'} <= set(fields):
        raise ValueError('CSV needs the headers aging_time_h,measured_reactive (optional: measured_total, sample_id). '
                         f'Found: {", ".join(fields) or "no header"}.')
    obs = []
    for line, r in enumerate(reader, start=2):
        if not any((v or '').strip() for v in r.values()):
            continue
        try:
            t = float(r['aging_time_h']); y = float(r['measured_reactive'])
        except (TypeError, ValueError):
            raise ValueError(f'Row {line}: aging_time_h and measured_reactive must be numbers.') from None
        if not (math.isfinite(t) and math.isfinite(y)) or t < 0 or t > 720 or y < 0:
            raise ValueError(f'Row {line}: time must be 0–720 h and concentration must be non-negative.')
        tot = (r.get('measured_total') or '').strip()
        obs.append(dict(row=line, aging_time_h=t, measured_mg_L=to_sio2(y, munit),
                        measured_total_mg_L=to_sio2(float(tot), munit) if tot else None,
                        sample_id=(r.get('sample_id') or '').strip()))
    if len(obs) < 2:
        raise ValueError('Provide at least two measurements.')
    if len(obs) > 5000:
        raise ValueError('At most 5000 measurements.')
    w = model_water(s)
    times = sorted({o['aging_time_h'] for o in obs} | {0.})
    seeds = seed_values(s['seed'])
    sims = {sd: {r['time_h']: r['reactive_mg_L'] for r in simulate(w, times, sd, s['mult'])} for sd in seeds}
    rows = []
    for o in obs:
        vals = [sims[sd][o['aging_time_h']] for sd in seeds]
        pred = sims[s['seed']][o['aging_time_h']]
        rows.append(dict(o, predicted_mg_L=pred, residual_mg_L=o['measured_mg_L'] - pred,
                         predicted_low_mg_L=min(vals), predicted_high_mg_L=max(vals),
                         within_seed_range=min(vals) - 1e-9 <= o['measured_mg_L'] <= max(vals) + 1e-9))
    e = np.array([r['residual_mg_L'] for r in rows])
    base = np.array([r['measured_mg_L'] - s['reactive'] for r in rows])
    notes = ['Residual = measured − predicted. The model was NOT refitted to your data, so this is a genuine prediction test '
             'for these conditions (one experiment is not general validation).',
             'Your assay protocol may not match the one used for the literature data; a constant offset can indicate a calibration or method difference.']
    zero = [r for r in rows if r['aging_time_h'] == 0]
    if zero:
        m0 = float(np.mean([r['measured_mg_L'] for r in zero]))
        if abs(m0 - s['reactive']) > .05 * s['reactive']:
            notes.append(f'Measured time-zero reactive silica ({m0:.1f} mg/L as SiO₂) differs from the entered starting reactive value '
                         f'({s["reactive"]:.1f}) by more than 5%. Check the starting definition before judging the model.')
    totals = [r['measured_total_mg_L'] for r in rows if r['measured_total_mg_L'] is not None]
    if totals:
        dev = max(abs(x - s['total']) for x in totals)
        notes.append(f'Measured totals deviate from the entered total by up to {dev:.1f} mg/L as SiO₂. '
                     'A closed bottle should conserve total silica; large deviations suggest sampling, filtration or wall losses.')
    return dict(kind='Prediction versus your measurements', rows=rows, n=len(rows),
                rmse_mg_L=float(np.sqrt(np.mean(e ** 2))), bias_mg_L=float(np.mean(e)),
                no_change_rmse_mg_L=float(np.sqrt(np.mean(base ** 2))),
                fraction_within_seed_range=float(np.mean([r['within_seed_range'] for r in rows])),
                display_unit=s['unit'], display_label=LABELS[s['unit']], factor_from_sio2=1 / UNITS[s['unit']], notes=notes)
