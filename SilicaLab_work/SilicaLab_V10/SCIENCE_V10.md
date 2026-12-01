# SilicaLab V0.10 — assessment, audit and the silica-fate workflow

Date: 2026-12-01. Read with `SCIENCE_V09.md` (equations of the inherited models, benchmark method). This document records what the code actually does, what was changed, and what evidence is still missing. No laboratory measurements were made or supplied for this release. All example data are synthetic and labelled `SYNTHETIC`.

## 1. What SilicaLab can currently tell you (plain language)

| Question | Answer quality | Where |
|---|---|---|
| Is my dissolved silica above amorphous-silica solubility at this temperature and pH? | **Well supported** (published solubility equation; ideal-activity approximation) | `silica_model.equilibrium_neutral`, `evaluate` |
| How does *reactive* (molybdate-measured "monomeric") silica decline with aging time at fixed pH, T, ionic strength? | **Provisional, literature-benchmarked.** Run RMSE vs published measurements 12–39 mg/kg for the ten 23 °C, I≈0.11 runs at pH 7.1–8.9 (start 396–600 mg/kg); much larger elsewhere (overall RMSE 111 mg/kg) | `kinetics.simulate`, wrapped by `fate.predict` |
| How much silica has converted to polymerized/colloidal forms? | **Inferred by mass balance only** (starting reactive − remaining reactive). Not measured in the benchmark data | `fate.predict` |
| How much is in small oligomers (dimer–tetramer) over time? | **Unavailable.** Only a 25 °C equilibrium snapshot with no time scale | `speciation.equilibrium` |
| Particle size, number, settling, filterability? | **Unavailable.** "Diameter" is a Gibbs–Thomson critical size; number/area assume all converted mass is in identical spheres | `kinetics.geometry`, `behavior.assess` (advanced page) |
| What would my molybdate test read? | **A bounded range.** Reactive silica responds with a rate you supply; converted silica response is unknown, so readings lie between "no colour" and "full colour" for it | `fate.assay_view` |
| Can a colour curve tell me how much silica is non-reactive? | **No,** not without an independent total-silica measurement; and even then the difference is method- and time-window-specific | `assay.fit_trace` |
| Do fast/slow fitted groups identify molecules? Are rates 0.42/0.03 min⁻¹ universal? | **No and no.** The new profile diagnostic shows amount/rate trade-offs are large at realistic noise | `assay.equivalent_fits` |
| Antiscalant effectiveness, membrane deposition, RO recovery limits? | **Not modeled.** No supplied data support these | — |

## 2. Implemented workflows (audit of existing code)

| Workflow | Kind | Readiness |
|---|---|---|
| Bulk aging kinetics (`kinetics.simulate`, Scott-type 4th-order neutral-excess rate with curvature-limited area and an assumed 0.1 mg/L seed) | Simulation of a published rate-law form | Provisional; most useful feature |
| Solubility and saturation (`silica_model.evaluate`) | Calculation from published equation | Good within 0–80 °C (ideal activity) |
| Literature benchmark (`benchmark_v09.py`, 48 runs/923 points) | Comparison with published measurements | Good as a diagnostic; **not** independent validation (same data informed the original coefficients) |
| Molecular equilibrium DP1–4 (`speciation.py`) | Thermodynamic calculation, 25 °C | Transcription verified; applicability to dilute supersaturated water untested; no time scale |
| Kinetic molybdate forward model / fitting / calibration (`assay.py`) | Operational response model; fits of user data | Mathematically sound; **no measured assay data supplied**; rates are inputs, not constants |
| Behavior maps, planner, sensitivity, curve comparison (`planning.py`, `lab.py`) | Simulation sweeps | Demonstration / planning aids |
| Product screening database and dose suggestions (`decision.py`) | Rule-based QC on user endpoint data | Provisional heuristics; endpoint loss ≠ RO protection |
| Literature explorer | Raw published data | Useful reference |

## 3. Prioritized findings

### Essential scientific / numerical findings

1. **The "starting silica" was ambiguous.** The kinetic engine takes *reactive* silica as its initial state (`lab.py: water()` label "Feed / batch reactive silica"; `kinetics.simulate` sets `c0` from `feed`), while the molecular module re-interprets the same number as *total* silica (`speciation.speciation`, `total=evaluate(w)['bulk_mg_L']`). A beginner entering "250 mg/L silica" could not tell which was meant. **Fixed in V0.10:** `fate.starting_water` takes total silica (required) and initial reactive silica (optional, flagged *assumed = total* when blank) and carries the difference as pre-existing non-reactive silica.
2. **Only one silica quantity is actually predicted over time.** `kinetics.simulate` has a single state variable, reactive silica. "Transformed" is `c0 − c` (`kinetics.py`, return statement). Oligomers are not a kinetic state; particles are not a population. The V0.7 UI note says this, but the opening page presented a "distribution". **V0.10** labels each category as *input / predicted / inferred / unavailable / not modeled* (`fate.availability`).
3. **The benchmark concentration range excludes typical user questions.** Every eligible literature run starts at 396–889 mg/kg SiO₂ (`benchmark_v09.json`). A 250 mg/L prediction is therefore an extrapolation of the *onset* of conversion. Near 250–300 mg/L the onset is dominated by the unmeasured seed: at 300 mg/L, pH 7, 25 °C, 24 h, reactive silica is 299 / 295 / 272 / 239 mg/L for seed 0.01 / 0.1 / 1 / 10 mg/L. **V0.10** reports the seed ÷10/×10 range everywhere and flags concentration-range extrapolation (`fate.support`).
4. **The bridge between aging and the assay is narrower than the UI implied.** The benchmark workbook's measured column is `SiO2(mono) [mmol/kg]`; the kinetic model is compared with that quantity. So the defensible link is: *model reactive silica ≈ what the published molybdate protocol reported as monomeric silica*. I could not retrieve the methods section of Scott et al. (2024) to confirm reagent and reading time, so equivalence to the user's protocol is an open assumption. Converted silica's response is not modeled: Alexander (1953) reports that monosilicic acid reacts with excess molybdic acid by first-order kinetics and disilicic acid more slowly (via depolymerization), and colloidal silica reacts much more slowly; no rate for the model's converted pool exists. **V0.10** therefore gives readings as a band, not a number (`fate.assay_view`).
5. **Systematic late-time bias in the kinetic model.** For the seven 23 °C, I≈0.11 runs at pH 5.66–8.24, the model's final value exceeds the measured final value in every run (e.g. 2006-7: predicted 144 vs measured 114 mg/kg after 653 h). The model approaches solubility too slowly at long times. Long-aging predictions should be read as upper estimates of remaining reactive silica near these conditions. Not corrected (no refitting without independent data).
6. **Local fit intervals understate assay-parameter uncertainty.** On the lesson trace (noise 0.001 A, total supplied), `fit_trace` reports slow amount 101 mg/L with 95% interval 96–106, while the new profile analysis finds equally good fits from 94.5 to 111 mg/L. At 0.005 A noise the slow amount is unbounded within the rate limits (84 → >1600 mg/L). The two-component structure is decisively supported (one-component RMSE ten times larger) but the slow group's amount and rate are poorly identified from a 30-minute window. **V0.10** adds `assay.equivalent_fits` (profile likelihood with a linearised F threshold).
7. **Si vs SiO₂ was not selectable.** All internal units are SiO₂, but users and standards frequently report Si (factor 2.1393). **V0.10** adds `units.py`, a unit selector for starting water, measurements and calibration standards, and unit tests.
8. **Inherited, unresolved:** pKa 9.85 and pKw 14.0 fixed at 25 °C (`silica_model.Water`); mg/L ≈ mg/kg; second Scott corrigendum issue unverified; kinetic area uses `alpha·(c0−c+seed)` (neutral fraction × converted mass, `kinetics.geometry`), which reduces assumed solid area at high pH — follows the inherited reading of the published equation, unverified. No changes made because changing them requires the full corrected paper or new data.

### Software reliability findings

- CSV parsing raised raw Python errors (`could not convert string to float`) — now row-numbered messages (`assay.read_traces`, `assay.fit_calibration`, `fate.compare`).
- Missing request fields returned `'feed'` (a bare `KeyError`); invalid JSON returned a parser message. Now: "Missing required input: …", "Request body is not valid JSON." (`lab.Handler.do_POST`).
- `GET /?query` returned 404 — query strings are now ignored for routing.
- Displayed precision up to 6 significant figures implied unwarranted accuracy; the new pages show 3, the assay page 4, and floating-point noise (e.g. −2.8e-14) is shown as 0. Exports keep full precision.
- Stale labels: advanced page footer said V0.6; page title V0.9.
- Calibration storage is browser `localStorage` keyed by origin (port); the existing note to export JSON is retained. Not changed.
- Behaviour verified: original 51 tests pass; benchmark rerun in a copy reproduces `benchmark_v09.json` exactly; source data checksums unchanged.

## 4. New V0.10 equations

**Starting state.** Total T, initial reactive R₀ (default T), pre-existing non-reactive P = T − R₀. Kinetics run on R₀ only (unchanged engine).
**Accounting at aging time t (hours).** R(t) from `kinetics.simulate`; converted C(t) = R₀ − R(t); identity T = R(t) + C(t) + P checked to 1e-9 mg/L in tests.
**Seed range.** R(t) recomputed with seed ÷10 and ×10 (bounded to 0.0001–100 mg/L). A sensitivity, not a confidence interval.
**Assay reading for a sample aged t, read at assay time τ (minutes).** Lower bound L(τ) = R(t)·(1 − e^(−k τ)); upper bound U(τ) = L(τ) + C(t) + P. Optional user-assumed scenario S(τ) = L(τ) + (C + P)(1 − e^(−k′ τ)), always labelled an assumption. k is supplied by the user and labelled *illustrative* or *calibrated*.
**Comparison.** Residual = measured − predicted, no refitting; RMSE, bias, a "no change" baseline (measured − R₀) and the fraction of points inside the seed range.
**Equivalent fits.** For fixed (k_f, k_s) the response is linear in baseline and non-negative amplitudes (bounded least squares). Each rate is fixed on a 160-point log grid while the other is optimised; the best pair is refined continuously. Profile points with SSE ≤ SSE_min·(1 + p/(n−p)·F₀.₉₅(p, n−p)), p = 5, are reported. The nested test for the second component uses F = ((SSE₁ − SSE₂)/2)/(SSE₂/(n−5)). These are linearised approximations for nonlinear least squares; the independent-total constraint is not applied in this diagnostic.

## 5. Remaining limitations and validation needs

- **Aging experiments in your matrix:** at least 3 concentrations spanning 200–450 mg/L SiO₂, pH 7–8.5, 25 °C, sampled at 0, 1, 4, 8, 24, 48, 168 h, triplicate bottles, measured reactive silica plus an independent total (e.g. alkaline digestion) at start and end. This tests the onset extrapolation below 396 mg/kg and the seed assumption.
- **Assay calibration:** monomer standards (freshly prepared, fully developed), timed curves to measure *your* reactive-silica rate k, blank/drift, dilution, matrix spikes, Si vs SiO₂ standard labelling.
- **Converted-silica response:** age a supersaturated solution, then (a) filter/ultrafilter to separate size fractions, (b) run timed molybdate curves on each fraction, (c) digest for total. Only this connects converted silica to assay response; until then the band stays a band.
- **Oligomer dynamics:** requires published or measured time-resolved oligomer data (e.g. ²⁹Si NMR or ESI-MS literature). No such data are in the package.
- **Physics corrections pending primary sources:** full Scott corrigendum, temperature-dependent pKa/pKw and activity model, independent PHREEQC comparison.
- **Antiscalants, metals, deposition, RO:** future calibrated capabilities. Colour kinetics alone do not establish antiscalant effectiveness, deposition rates or RO protection.

## 6. Roadmap toward a validated silica-fate simulator

1. **Now (V0.10):** clear inputs, explicit units, mass accounting, assay bounds, prediction-vs-measurement comparison, identifiability diagnostic.
2. **Measure:** the aging and assay-calibration experiments above, stored with the CSV formats here (`aging_time_h,measured_reactive,measured_total`; `assay_time_min,absorbance,...`).
3. **Test without refitting:** use Step 4 to score predictions; keep whole experiments as held-out sets.
4. **Recalibrate only with held-out evaluation:** seed/onset parameter first (largest sensitivity near 250–350 mg/L), then late-time behaviour; report errors by concentration, pH and time window.
5. **Connect assay to forms:** fraction-resolved molybdate kinetics (filtration + digestion) to estimate a response model for converted silica, with uncertainty. Only then replace the band by a prediction.
6. **Extend chemistry:** temperature-consistent speciation/activity; then metals (Al, Ca, Mg, Fe) with published constants; then a separate membrane/deposition model with independent data. Antiscalants last, as calibrated empirical modifiers tested on held-out water.

## References checked for this release

- Alexander, G. B. (1953) J. Am. Chem. Soc. 75, 5655 — reaction of silicic acids with molybdic acid (first-order monomer reaction; slower dimer reaction via depolymerization). Checked via accessible copy/summary; exact rate values not transcribed.
- Icopini, Brantley & Heaney (2005) GCA 69; Conrad et al. (2007) GCA 71 — oligomerization tracked by decline of molybdate-reactive silica; nanocolloid formation (PSU records).
- Scott et al. (2024) GCA, doi:10.1016/j.gca.2024.02.017, and corrigendum — methods section not retrieved in this session; see SCIENCE_V09.md for prior verification status.
- Belton et al. (2010), Coradin et al. (2004), Jiji & Labbez (2025), Gunnarsson & Arnórsson (2000) — as cited in SCIENCE_V09.md; not re-verified here.
