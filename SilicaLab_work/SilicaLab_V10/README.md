# SilicaLab V0.10 — silica fate simulator (local)

**Start:** double-click `OPEN_SILICALAB_V10.bat` (Windows; creates `.venv` and installs numpy, scipy, openpyxl on first use), or run `python lab.py` with Python 3.10+. Keep the terminal open. The browser opens the main workflow.

## Main workflow (opening page)
The page answers: *"If I start with this much dissolved silica in this water, how much stays dissolved, how much changes into other forms, and what would my silica test measure over time?"*

1. **Define my starting water** — total silica (required) with an explicit unit (mg/L as SiO₂, mg/L as Si, or mmol/L Si), optional measured initial reactive silica, pH, temperature, ionic strength, aging duration.
2. **Predict what changes over time** — reactive silica (model prediction), converted silica (mass balance), total (conserved), solubility, seed-assumption range, accounting bar, category status table, support checks against literature runs.
3. **Explore what my assay would measure** — separate assay clock (minutes); a range of possible readings because the colour response of converted silica is unknown; optional labelled what-if rate.
4. **Compare predictions with real measurements** — CSV `aging_time_h,measured_reactive[,measured_total,sample_id]`; no refitting.

A guided first experiment (250 mg/L as SiO₂, pH 7, 25 °C, 24 h) is built into the page.

Other pages: **Measurement lab** (`/assay`) — guided lesson "same 15-minute reading, different curves", virtual spectrophotometer with *starting silica amounts (simulation inputs)*, curve fitting, new *equivalent fits* identifiability analysis, calibration library (standards in mg/L as SiO₂ or Si). **Advanced research tools** (`/advanced`) — the former opening page and all V0.5–V0.9 tools, unchanged.

Read `SCIENCE_V10.md` for the assessment, findings with code references, new equations, limitations and roadmap. Tests: `python -m unittest discover -v` (70 tests; see `test_results_v10.txt`).

All concentrations are mg/L as SiO₂ internally; 1 mg/L as Si = 2.1393 mg/L as SiO₂. Aging time is hours; assay time is minutes. Files and examples marked SYNTHETIC are not measurements.

---

# SilicaLab V0.9 — local numerical laboratory

Double-click `OPEN_SILICALAB_V09.bat` in this folder. The prepared local `.venv` is ready on this computer. The portable ZIP requires an approved Python 3.10+ and dependency installation on first use. `SILICALAB_PYTHON` can specify an interpreter explicitly. The launcher chooses a free loopback port and opens the browser; keep its terminal open.

The existing water-chemistry interface remains the opening page. Select **Kinetic molybdate laboratory** in the header to open the new tools:

1. **Virtual spectrophotometer**: assign total/fast/slow/non-reactive concentrations, rates, calibration, dilution, timing, baseline and noise; run and export. The equal-15-minute demo is explicitly SYNTHETIC.
2. **Experimental curve fitting**: import CSV with `assay_time_min,absorbance`, select one/two components and fixed/variable rates, and optionally supply digested total. Inspect residuals, identifiability, mass differences and replicate comparisons. Never interpret the total-minus-window difference as a definitive non-reactive pool.
3. **Calibration library**: fit standards, retain method notes, apply saved slopes/intercepts and export/import the JSON library. Local browser storage depends on browser and server port; export records before changing either.
4. **Chemistry audit & benchmarks**: compare run-level residuals and performance by chemistry; export all diagnostics. The original model and benchmark outputs remain available.

Try `examples_SYNTHETIC/paired_samples_replicates_SYNTHETIC.csv` with slope 0.02, intercept 0, dilution 10, fixed rates 0.42 and 0.03 min⁻¹, two components. It contains six simulated traces, not experimental product results. Truth and fitted results are included. `python generate_synthetic_examples.py` reproduces them.

Read `SCIENCE_V09.md` for the audit, equations, source provenance, benchmark interpretation, uncertainty and limitations. `CHANGELOG.md` records scientific changes. Exact Jiji/Labbez source files and checksums are in `sources/jiji_labbez_2025`. `legacy_kinetics_v08.py` and `legacy_speciation_v08.py` preserve reference code.

Developer commands from this folder:

```text
.venv\Scripts\python.exe -m unittest discover -v
.venv\Scripts\python.exe benchmark_v09.py
.venv\Scripts\python.exe generate_synthetic_examples.py
.venv\Scripts\python.exe lab.py --port 0
```

`requirements-tested.txt` records the actual tested Python 3.12 dependency versions; `requirements.txt` retains portable installation requirements. No API key, cloud backend or external frontend library is needed. Existing SQLite schema is unchanged; no old research database was imported.

## Historical release notes below

The following material is retained for provenance. V0.9 instructions and SCIENCE_V09.md supersede older startup/test status and graph-read constant statements.

---

# V0.8 fresh-launch package

Extract all files into a new folder, then double-click `OPEN_SILICALAB_V08.bat`. It creates `.venv_v08`, uses absolute requirements and server paths, and requests an available loopback port from the operating system. Open the URL printed in the terminal if your browser does not open. Older examples below mentioning port 8765 apply only to manual launches using the default port. No scientific model changes. Windows batch execution not verified on Windows.

# SilicaLab V0.8 — Numerical chemistry update

Extract the full ZIP, install Python 3.10+ if needed, and double-click `OPEN_SILICALAB_V08.bat` (Windows). No need to install a previous version. First installation may require network/IT permission. Alternatively run `python -m pip install -r requirements.txt` and `python lab.py`. Local browser URL: http://127.0.0.1:8765. Windows launch not verified in this environment.

**New in V0.8:** Water behavior adds conditional particle geometry and a preview of the independent 25°C molecular-equilibrium model. Molecular speciation shows monomer/dimer/linear and cyclic trimer/cyclic tetramer concentrations, charge states and two equilibrium scenarios with/without amorphous solid. Enter water conditions and run simulation; select Molecular speciation. The new calculation interprets the initial bulk concentration as total silica, not reactive silica, and does not predict time-dependent oligomer formation. Uses graph-read formation constants and Davies activity approximation; no new lab validation. Model accuracy shows 48 usable literature blocks and individual errors. All existing tools retained. No product database migration is automated: copy your prior SQLite research database to the new folder only after backing it up (same schema, see prior instructions below).

See SCIENCE.md for equations, sources, applicability, numerical benchmark and limitations. Run `python -m unittest discover -v` for regression tests. The original bulk kinetics are unchanged.

---

# SilicaLab 0.7 | Local research application

Windows: extract the entire ZIP, install Python 3.10–3.13 if needed, then double-click `OPEN_SILICALAB_V08.bat`. First launch creates a private environment and installs dependencies (internet and permission required). The application opens your browser at http://127.0.0.1:8765. Keep the terminal open; Ctrl+C or close it to stop. No external web services are used by the application. It listens only on loopback. On a managed computer, follow IT software installation policies.

Manual setup (Windows): `py -3 -m venv .venv`, then `.venv\Scripts\python.exe -m pip install -r requirements.txt` and `.venv\Scripts\python.exe lab.py`. macOS/Linux: `python3 -m venv .venv`, `.venv/bin/python -m pip install -r requirements.txt`, `.venv/bin/python lab.py`. Alternate port: `python lab.py --port 8766`.

## Workflow
- Simulator: enter concentrate chemistry and feed/recovery or a direct batch concentration (recovery 0), simulate the original V0.3 kinetics and export results. Optional surface enrichment is assumed, not calculated.
- Benchmarks: browse the eight original comparisons and complete source inventory.
- Sensitivity: sweep one variable, keeping other conditions fixed; compare transformed fractions at a specified time.
- Experiment fitting: upload CSV with `time_h,reactive_mg_L` (at least four points including time zero); use actual batch pH, temperature and ionic strength in the left panel. The first measured concentration overrides feed, recovery and CP. Fits an effective rate multiplier, not antiscalant efficacy. Export fitted and measured curves. Data stays in local app memory until reload; save exports as needed.
- Science: read the inherited model assumptions and source links.

The V0.3 numerical engine and original data are preserved. No new physical validation in V0.5. The model is a fixed-chemistry closed-parcel approximation; it does not calculate RO deposition, real membrane scaling onset, aggregation, metal effects, or antiscalant dosage. Particle diameter is a theoretical curvature-equilibrium quantity, NOT a DLS measurement. The second corrigendum issue remains unverified. See SCIENCE.md.

## New in V0.5
- Behavior maps & planner: choose pH × batch silica, temperature × batch silica, or recovery × feed silica; customize the bounds and 9, 15 or 21 grid points per axis. Each cell is a full closed-parcel endpoint simulation. View transformed fraction or mass, saturation ratio, or remaining reactive concentration. Select a cell for its kinetic curve. Export the grid.
- Maps inherit sidebar duration, chemistry not swept, seed and multiplier. Batch maps use recovery 0 and CP 1, regardless of sidebar mode. Recovery maps use the entered enrichment factor and require RO mode in the UI. Concentration, pH, temperature and ionic strength describe fixed evaluated conditions, not changing RO stage chemistry.
- Hatched cells are outside the strongest reported fourth-order neutral excess range (2–8 mmol/kg) or published temperature, pH or ionic strength bounds. This is a support flag, not a confidence interval or evidence of no reaction. All results remain exploratory.
- Planner chooses up to four distinct conditions: lowest modeled fractional loss, partial transformation (10–60% loss and >=10 mg/L absolute loss, closest to 30%), a transition (>=5 percentage-point change to a neighboring grid cell), and a high-loss challenge (>=20%). Prefers in-range candidates for the last three roles. Roles without a candidate are omitted. These thresholds are design heuristics, not detection limits or a validated DOE. The high-loss challenge is not a measured positive control. Export the suggested conditions, then choose appropriate replicates, blanks and sampling intervals. A recovery-map condition is a batch-equivalent concentration, not a recommendation to operate an RO system at that recovery.
- Curve comparison: upload up to four independent batch CSVs, each with time_h and reactive_mg_L, time zero first, and individual pH, temperature, ionic strength. Common seed and multiplier come from sidebar; the model is not refitted. Compare predictions and measured data at the observed timestamps, with RMSE and no-change baseline. Each plot has its own axis limits. The built-in demo uses synthetic example data only. Export measured and predicted curves and residuals. The original fitting tab is still available for individual experiments.

## Test status
All ten numerical unit tests passed (six inherited and four new tests). All three 225-cell heatmaps, cell drilldown and two synthetic curve comparisons were exercised in Chromium via an in-memory fetch bridge to the actual localhost HTTP server. The browser sandbox blocked direct navigation; the screenshots are from this harness. The Windows launcher remains untested on Windows. No new experimental validation or physics changes in V0.5.

## V0.6 — Research decisions and literature explorer

All V0.5 tools remain. Launch with `OPEN_SILICALAB_V08.bat` (Python 3.10+, first launch installs dependencies). New tabs: Research decisions and Literature explorer.

1. In Research decisions, set sidebar duration, temperature and ionic strength. Click Find challenge. The default 12 scenarios (250/300/350/400 mg/L × pH 7/7.5/8) at 25°C, 0.1 mol/kg, 48 h, seed 0.1 and multiplier 1 select 350 mg/L, pH 7 (41.33% modeled loss), and 250 mg/L, pH 7 (0.22% loss) as reference. Predictions are not validated in your lab.
2. Download CSV template. One row per independent reaction bottle; use a unique campaign ID for one matched chemistry, endpoint and assay batch; record matrix identity, nominal SiO2, actual T0 and endpoint. Product dose is mg formulated product/L (not active), metal concentrations mg element/L. Use Control with dose zero. Unknown metals cannot be silently entered as zero. Do not combine different matrices or independent campaigns. Include actual measured controls in every campaign. The file `example_product_screen_SYNTHETIC.csv` is a demonstration, NOT experimental data; use a separate copy of the app or remove these rows before real work.
3. Import CSV, which saves rows to `research.sqlite3` in the application folder. Duplicate keys are rejected; import is atomic. Back up using Export database or copy the SQLite file when the app is stopped. To migrate between versions, export and import CSV. Do not run from inside the ZIP. Delete individual rows only after checking the selection. No synthetic results preloaded.
4. Select campaign, enter products and allowed dose grid, and Analyze & recommend. Inhibition uses relative loss normalized to measured T0, not a dissolved silica mass balance or RO deposition. Thresholds (control loss >=20% and >=20 mg/L, n>=3, control CV<=20%, T0 within 5%) are provisional screening rules; assay blanks, spike recovery, drift, pH and temperature control must also be checked manually. Approximate SE is descriptive and assumes independent bottle observations; shared controls correlate treatment estimates. No statistical superiority or validated optimum is claimed. Recommendations use observed means and predefined dose grid, and never infer effectiveness outside measured chemistry. Confirm passing conditions independently before RO validation. If controls fail, correct or repeat the campaign, do not add unmatched controls from a new batch. Not Bayesian optimization.
5. Literature explorer accesses all 61 source blocks in original workbook, filtering temperature and pH; repeated IDs distinguished by column. Plot and export raw reported time and concentration units. Suspected source unit inconsistency remains uncorrected. Existing eight-run numerical benchmark unchanged. Evidence notes include links to studies of mixed metal scaling and static/dynamic performance; no numerical metal correction is implemented.

### Tests and limits
`python -m unittest test_app test_planning test_decision -v` runs 17 tests, including atomic storage, matrix mismatch rejection, QC, dose suggestions and shortlist. JavaScript syntax checked with Node. No Windows testing or full browser interaction verification for V0.6. This version is local and has no external frontend dependencies. It does not predict membrane deposition, metal kinetics, or commercial dosing, and no reduction in real-world workload has yet been demonstrated.

## V0.7 — Water behavior calculator
The opening tab now shows the numeric endpoint distribution and exact sampling-time predictions (including 1, 5 and 15 minutes when within the selected duration). Default example is a 350 mg/L batch, pH 7, 25°C, ionic strength 0.1 mol/kg, 48 h. Set actual evaluated chemistry on the left. RO mode assumes complete silica rejection and fixed concentrate chemistry, not an axial or transient RO model. If you supply enrichment above 1, a separate enriched-parcel scenario is shown; it does not predict membrane deposition. Seed sensitivity compares the entered effective seed offset divided and multiplied by ten, clipped to app bounds; it is not a statistical confidence interval. All concentrations as SiO2. All existing modules remain accessible; no change to the physical kinetic model. No new independent validation. Export includes input conditions and parcel identity. Run tests with `python -m unittest test_app test_planning test_decision test_behavior -q`. All 20 tests passed; inherited SQLite connection resource warnings were observed during the test run. Windows remains untested.

## Final V0.9 verification

51 tests passed; frontend JavaScript syntax passed; actual Windows launcher and live HTTP version/chemistry checks passed. The original V0.8-only test run initially failed six Windows database cleanup checks; V0.9 fixes these. See AUDIT_V09.md and release_verification.json.
