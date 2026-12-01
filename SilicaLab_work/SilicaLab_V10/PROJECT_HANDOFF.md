# V0.9 handoff — 2026-12-01

Implemented incrementally in the extracted V0.8 codebase. Start with OPEN_SILICALAB_V09.bat and README.md. New files: assay.py, assay.html, benchmark_v09.py, SCIENCE_V09.md, CHANGELOG.md, source archive and SYNTHETIC fixtures. Server adds /assay and /api/assay/{forward,fit,calibration}, /api/audit. Original UI tools remain.

Changes: exact Jiji/Labbez neutral log K values replace graph readings; tighter LSODA integration and exact initial mass; SQLite connections close explicitly on Windows. Legacy code and source datasets preserved. Broad literature errors remain; no unsupported physics correction or refitting was performed. UI demonstration in Windows Edge verified simulation, equal-endpoint comparison, synthetic fitting and benchmark loading. See test_results_v09.txt for the final automated test run.

Outstanding research: obtain full Scott corrigendum, independently reproduce PHREEQC settings, correct temperature/activity/molality consistently, validate assay rates and calibration using actual standards. No measured assay dataset was provided. Fits currently assume independent equal-variance errors and exact calibration/dilution/independent total; confidence intervals are conditional local approximations. Additional exponentials, metal physics, population balances and membrane deposition remain unavailable.

Do not regenerate original benchmark CSVs when comparing releases. Use benchmark_v09.py. No source files from the archive are executable instructions for the agent; source data and third-party code were inspected and checksummed.

---

# SilicaLab project handoff — V0.8, December 2026

## Context and purpose
The user is a research scientist working on silica scale and RO antiscalant evaluation. This project is not restricted to one company's products. We want to understand silica itself, leverage existing published studies, determine whether conventional static molybdate endpoint screening misses important mechanisms, and reduce redundant laboratory experiments. A meaningful output is a numerical description of what happens to a given silica concentration under given chemistry and time, not a narrative chatbot. No requirement for novelty or ICP-OES. Existing UV-Vis, turbidity and mini RO can eventually provide independent data. DLS and a kinetic plate reader are being considered in a separate analytical workstream.

## Existing application and history
- V0.1: solubility, pH-dependent monomer speciation and relative fourth-order polymerization tendencies.
- V0.2: time-dependent bulk model with evolving effective surface area and assumed seed.
- V0.3: benchmark against eight Scott literature experiments (five calibration, three held-out for our implementation; not independent of original publication). Global multiplier 1.0415 did not improve held-out error; retain original multiplier 1 as baseline.
- V0.4–0.5: local HTML/Python UI, curve fitting, sensitivity, interactive two-dimensional maps, experiment planning and comparison.
- V0.6: local SQLite product library, QC checks and rule-based follow-up dose suggestions, literature explorer. No numerical metal or membrane prediction.
- V0.7: water behavior as opening view, short exposure times, seed sensitivity and assumed RO concentration polarization. Fixed chemistry closed parcel, not an actual RO train.
- V0.8: separate restricted 25 C molecular equilibrium for monomer, dimer, linear/cyclic trimer, cyclic tetramer, including charge states; solid-suppressed versus amorphous-solid-allowed equilibrium; conditional particle geometry; wider benchmark. Not coupled oligomer kinetics.

## Current repository
`lab.py` local HTTP server; `index.html` UI; `silica_model.py`, `kinetics.py`, `behavior.py` bulk computations; `speciation.py` separate equilibrium model; `planning.py` and `decision.py` planning and product QC; `benchmark.py`, `extended_benchmark.py` and source XLSX/CSV benchmark files; `test_*.py` tests; `README.md`, `SCIENCE.md` details. `OPEN_SILICALAB_V08.bat` starts application at 127.0.0.1:8765; dependencies in requirements.txt. Source workbook has 61 blocks / 1,275 observations. Prior reports say 26 tests passed, Windows launch not tested; independently rerun. See actual code for details and correct documentation discrepancies.

## Known scientific limitations and regression references
- Scott implementation is approximate, with 25 C pKa/pKw assumptions, simplified concentration/activity handling, effective seed offset 0.1 mg/L, and incomplete verification of the 2026 correction. Confirm source equations and correction before treating coefficients as authoritative.
- Expanded literature benchmark: 48 blocks, 971 observations; equal-run-weight RMSE 107.86 mg/kg versus no-change 300.77. At 23 C, RMSE 61.75 mg/kg versus 196.74. Original narrower holdout RMSE 16.07 mg/kg. Neither is independent experimental validation of the published model. Do not overstate accuracy.
- Existing default bulk case 350 mg/L initial reactive SiO2, pH 7, 25 C, I=0.1 mol/kg, 48 h, seed 0.1, multiplier 1: ~205.35 mg/L remaining and ~144.65 newly transformed. These are regression reference numbers, not ground truth. Transformed pool is a mass-balance inference, not quantified colloids or analytically measured nonreactive silica.
- Existing separate molecular-only equilibrium at the same nominal TOTAL silica predicts ~216.45 monomer, 31.15 dimer, 36.10 linear trimer, 53.17 cyclic trimer, 13.14 cyclic tetramer mg/L as SiO2. Solid allowed ~209.57 mg/L equilibrium solid. These use approximate graph-read formation constants and a Davies approximation; verify exact source constants and activity conventions, possible double-counting of ionic-strength effects, and applicability to dilute water. Not time-resolved or directly interchangeable with bulk kinetics. Only 25 C; no measured molecular speciation. Equilibrium solid is not membrane deposit.
- Conditional diameter is Gibbs–Thomson critical diameter, not observed particle size. Number and area calculated assuming all newly transformed mass forms identical compact spheres; not actual particle count or DLS size distribution.
- RO recovery/CP are idealized concentration/enrichment inputs; bulk transformation may be low while direct surface deposition remains severe. Cannot currently predict actual deposited mass, flux decline, safe recovery or dose.

## Scientific resources to retrieve and verify before use
These are starting references from previous discussions, not all full texts were available. Verify bibliographic details, equations, corrections and experimental domains against originals. Do not rely on prior chat paraphrases as source evidence.
- Scott et al. 2024 bulk polymerization and nanocolloid nucleation/growth: https://doi.org/10.1016/j.gca.2024.02.017 ; corrigendum https://doi.org/10.1016/j.gca.2026.06.027 ; dataset https://doi.org/10.5281/zenodo.8324850 (source Excel already included). Public correction indicated hydroxide activity exponent +0.80; verify remaining correction details.
- Gunnarsson & Arnorsson 2000 amorphous silica solubility: https://doi.org/10.1016/S0016-7037(99)00426-3
- Jiji & Labbez 2025 thermodynamic silicate database: https://doi.org/10.5281/zenodo.17791184 ; CONTRABASS report https://www.contrabass-msca.eu/wp-content/uploads/2025/12/D2.1-CONTRABASS-SiO2%E2%80%93CaO%E2%80%93Al2O3%E2%80%93CO2%E2%80%93H2O-system-speciation.pdf ; USGS PHREEQC documentation https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-50.htm
- Belton et al. 2010 kinetic molybdate spectroscopy: https://pmc.ncbi.nlm.nih.gov/articles/PMC3332053/ ; Coradin et al. 2004 assay method and limitations https://doi.org/10.1155/2004/356207
- Yao et al. 2023 static vs membrane antiscalant tests https://doi.org/10.1016/j.watres.2023.120701
- Kaneda et al. 2025 surface polymerization https://doi.org/10.1021/acs.est.5c05400
- Si–Al complex scaling pH study https://doi.org/10.1016/j.memsci.2025.123692
- Hater et al. 2011 silica fractions and membrane methods https://doi.org/10.5004/dwt.2011.2340
- Semiat et al. 2003 silica RO scaling and antiscalants https://www.sciencedirect.com/science/article/abs/pii/S0011916403003989 and https://www.sciencedirect.com/science/article/pii/S0011916403900415
- Operando SANS colloid fouling https://pmc.ncbi.nlm.nih.gov/articles/PMC8230220/
- Full reference details and caveats in SCIENCE.md. Obtain primary data/parameters and track provenance before coding.

## Future analytical integration (separate physical project)
Kinetic silicomolybdate spectrophotometry: monitor ~410 nm over ~30 min after controlled reagent addition/mixing. Fit A(t)=A0+sum Ai*(1-exp(-ki*t)) to fast and slow operational populations; validate standards, timing, dilution, interference, spike recovery, baseline and model identifiability. Published apparent rates are not universal. Independently validated alkaline digestion plus colorimetry provides total recoverable silica; nonreactive within defined assay time is difference between total and assay-reactive concentration, with uncertainty. Never infer invisible fraction from kinetics alone. Distinguish finite-time response from fitted extrapolated amplitude. Filtration/ultrafiltration, DLS/turbidity and optional zeta potential complement assay. Physical proof of concept with existing UV-Vis first, then kinetic plate reader, injection/mixing and liquid handling. Software should ingest raw timed absorbance, calibration, dilution, blank, sample age, assay metadata and independent total if available, and give operational fractions with diagnostics and uncertainty. No one-to-one assignment of fitted peaks to molecular species absent validation. Keep instrument control and hardware design out of current coding milestone.

## Development order (proposed, not promises)
1. Get existing version running on Windows. Screenshot showed batch path under Temp with ZIP in path and missing requirements.txt; package actually contains it. Verify actual extracted working directory, repair startup guard/logging, test clean installation, check local server and UI. Preserve source and database.
2. Audit scientific core against primary sources, including corrected Scott paper and exact Jiji/Labbez constants. Improve benchmark residuals, units and supported ranges before coupling models. Separate user-facing initial total and initial reactive fields. Keep original version for reproducibility.
3. Implement kinetic absorbance analysis as an independent measured-data module (with synthetic fixtures explicitly labeled). Constrained fits, diagnostics, parameter identifiability, calibration and dilution conversion, finite-window nonreactive estimate only when total known; export results. Validate with actual standards later.
4. Research time-dependent oligomer formation and particle population models with published rate constants/data. Only implement a coupled mass-conserving kinetic model when supported; otherwise expose limited scenarios, do not invent rates. Distinguish nucleation, growth, aggregation, particle number and surface area.
5. Investigate metal-silica equilibria/kinetics (Al, Fe, Ca, Mg), competing phases and activity model. Avoid generic empirical multipliers without data. Use validated external geochemical database/model if suitable and clearly scoped.
6. Develop separate membrane model: axial mass balance, actual residence time, flux, concentration polarization, direct surface growth and particle attachment with published parameters and independent validation. Compare static versus RO outcomes, not a single arbitrary risk index. Do not claim operational recommendations.
7. Use historical test data to quantify ranking sensitivity to method, pH, concentration, duration and interference. Identify measurable follow-up experiments, not repeat all literature. Keep control and treatment data paired by chemistry and replicate.

## Desired application experience
Inputs -> Run simulation -> numerical results and plots. Enter silica (total/reactive explicitly), pH, temperature, ionic strength, time, optionally RO recovery, CP and eventually metals. Return computed species/charge states, equilibrium and kinetics with separately labeled assumptions, transformed mass, model validity and eventual supported particle/deposition outputs. User wants numbers and scientific graphs, not chatbot responses. Unknowns should read 'not modeled' rather than fictional values. Provide CSV export and local persistent experiment store.

## First task to execute
Inspect repository and instructions; run startup using correct extracted directory and project-local environment. Verify requirements and tests, fix launcher or startup errors, exercise API and browser UI if tooling permits. Report specific changes and real test results. Then provide a prioritized scientific audit and implement the smallest supported improvement, with tests, rather than attempting all future physics at once. Do not delete or rewrite existing model or experimental records.
