# SilicaLab V0.9 scientific audit and equations

Audit date: 2026-12-01. Numerical verification and literature benchmarking are distinct from independent laboratory validation. No new experimental measurements were supplied or generated.

## Audit findings and implemented corrections

| Area | Finding | V0.9 treatment |
|---|---|---|
| Concentration units | The inherited kinetics use numerical mg/L approximately equal to mg/kg water. This is not a density or solvent-mass conversion. | Retained and explicitly disclosed; benchmark exports retain mg/kg water. Do not use for concentrated brines quantitatively without a consistent molality/activity reformulation. |
| Solubility | The inherited temperature equation matches the authors' published expression. | Retained. `log10 K = -8.476 - 485.24/T - 2.268e-6 T² + 3.068 log10 T`, T in kelvin. Its conversion to mg/L assumes ideal neutral activity and approximately 1 kg water/L. |
| Molecular formation constants | Three V0.8 constants were graph estimates. | Replaced with exact archived log K: dimer 1.3000, linear trimer 3.6200, cyclic trimer 3.7900, cyclic tetramer 5.5130. |
| Deprotonation | All finite implemented parameter tuples match the downloaded source parameter file. | Automated transcription tests added. Missing steps remain omitted rather than invented. |
| Activities | Effective pKa parameters account for intramolecular interactions; the source generator emits thermodynamic reaction log K for geochemical software. This does not by itself remove the need for interspecies activity coefficients. | Davies approximation retained, with fixed supplied ionic strength, prescribed activity-based pH, unit neutral activity, no charge balance. Exact reproduction of the authors' PHREEQC activity settings remains unverified. |
| Temperature | Molecular database is 298 K; bulk pKa=9.85 and pKw=14 are fixed approximations. | Molecular calculation stays restricted to 25 °C. Temperature warnings retained. No arbitrary temperature corrections added. |
| Bulk coefficients | The accessible corrigendum confirms +0.80 hydroxide exponent. Full second correction could not be retrieved. Original paper reports ionic exponent 0.648 versus inherited rounded 0.65. | Retain the physical coefficient set as a provisional reference pending complete corrigendum verification. No claimed recalibration or corrected published model. |
| Seeds and area | Effective seed 0.1 mg/L is assumed; inferred area uses neutral loss and curvature-derived radius. This is not an experimentally measured nucleus population. | Retain and report seed sensitivity. No interpretation as actual DLS diameter or membrane deposit. |
| Integration | Independent Radau comparison found about 0.004 mg/L disagreement at the legacy tolerance in a selected induction-sensitive case. | LSODA rtol and atol tightened from 1e-8 to 1e-11. Exact t=0 concentration enforced to prevent false particle mass from floating-point roundoff. |
| Silicon mass | Kinetic transformed pool is C0−C; molecular mass sums n times molecular concentrations. | Conservation, nonnegativity, analytical constant-area solution, and independent-solver tests added/retained. |
| Windows storage | SQLite transaction context managers did not close connections, causing six Windows cleanup failures. | Explicit connection closure added; schema unchanged. |

Sources: [Gunnarsson and Arnórsson author record](https://iris.hi.is/en/publications/amorphous-silica-solubility-and-the-thermodynamic-properties-of-h/), [Scott original](https://doi.org/10.1016/j.gca.2024.02.017), [corrigendum author record](https://iris.landsbokasafn.is/en/publications/corrigendum-to-silica-polymerization-and-nanocolloid-nucleation-a/), [Jiji and Labbez database](https://doi.org/10.5281/zenodo.17791184), [USGS SOLUTION_SPECIES](https://water.usgs.gov/water-resources/software/PHREEQC/documentation/phreeqc3-html/phreeqc3-50.htm).

The unmodified `legacy_kinetics_v08.py` and `legacy_speciation_v08.py` preserve numerical reference implementations. Original workbook and existing benchmark CSVs are unchanged. The uploaded ZIP remains untouched.

At total 350 mg/L, pH 7, 25 °C and I=0.1, exact formation constants change molecular-only monomer from 216.4471 to 217.1536 mg/L; dimer 31.3551, linear trimer 35.6216, cyclic trimer 52.4679 and cyclic tetramer 13.4018 mg/L. These are calculated restricted equilibria, not measured fractions. Exact constants improve transcription, not proof of applicability to RO water.

## Benchmark method and interpretation

`python benchmark_v09.py` reads the entire supplied workbook: 61 blocks, 1,275 numeric observations. It retains the previous eligibility rules and exclusions, leaving 48 blocks and 971 observations. The first observation initializes each run and is excluded from new error scoring, leaving 923 scored observations. Repeated IDs stay in the same split; exact duplicate blocks are excluded. Nonzero starting times are shifted, never discarded silently. An anomalous concentration-unit run is excluded without guessing its units.

The five original training IDs, three original holdout IDs and 40 expanded evaluation runs are kept separate. No V0.9 fitting occurs on any of them. Original coefficient fitting used this literature dataset, so even held-out implementation checks are not independent external validation. Original fit results and multiplier remain available separately.

For each run, e=prediction−observation; RMSE=sqrt(mean(e²)), MAE=mean(abs(e)), bias=mean(e). Across runs, RMSE=sqrt(mean(run RMSE²)); MAE and bias average the run metrics. No-change baseline holds the initial observation constant. Time-dependent residuals and groups by pH, temperature, ionic strength and initial concentration are exported in `benchmark_v09.json` and shown in the application.

| Split | Runs | Scored points | RMSE | MAE | Bias | No-change RMSE |
|---|---:|---:|---:|---:|---:|---:|
| Training reference | 5 | 116 | 47.147 | 31.750 | 10.511 | 181.432 |
| Original holdout | 3 | 64 | 16.507 | 13.328 | 4.070 | 174.436 |
| Expanded evaluation | 40 | 743 | 120.498 | 73.488 | −7.380 | 330.000 |
| All eligible | 48 | 923 | 111.124 | 65.380 | −4.801 | 309.969 |

All error concentrations above are mg/kg water. They differ from historical 107.86 mg/kg overall RMSE because V0.9 excludes initialization points. With the same scoring, tightened integration gives 111.123606 versus legacy 111.123650 mg/kg RMSE; maximum prediction change is 0.007525 mg/kg. Solver precision does not explain the scientific prediction error.

Residual patterns support further physical investigation, not causal conclusions. Below pH 6 mean bias is +32.48 mg/kg, whereas above pH 8 it is −47.55 mg/kg: the inherited response does not reproduce all pH dependence. RMSE is 64.26 mg/kg at 23 °C, 155.78 at 40 °C and 179.07 at 58 °C; temperature-dependent dissociation and hydroxide activity require attention, but temperature is confounded with other chemistry and concentration. Runs starting below 500 mg/kg have RMSE 25.28 versus 127.48 for 500–1000 mg/kg. Fourth-order excess dependence amplifies initial-condition and activity errors. Low ionic strength (<0.05) RMSE is 124.20 versus 105.86 at 0.05–0.15. These groups are unbalanced and do not isolate effects experimentally.

Seed, rate multiplier, pKa, pKw, ionic strength and temperature sensitivity is included. At the default case, pKw ±0.2 shifts the endpoint by roughly −12.68/+17.42 mg/L; this is a perturbation study, not a recommended correction. No supported prediction interval exists for the bulk model: parameter/model uncertainty and systematic errors cannot be represented by a seed range alone.

## Kinetic molybdate model

The assay engine is independent of water aging and molecular equilibrium. It uses the requested operational response model:

`A(t) = b + (s/D) Σ C_i [1−exp(−k_i t)]`.

t is minutes after reagent addition, k is min⁻¹, C is original-sample mg/L as SiO2, D is original sample concentration divided by final assay concentration, and s is absorbance per mg/L in the final assay mixture. D must include reagent dilution. b is total baseline absorbance. Forward mode defines b=calibration intercept+sample baseline offset. Inverse mode fits b freely, keeping the calibration intercept separate as metadata; both cannot be independently identified from the same response curve.

The same complete-response calibration slope is assumed for both operational components. This is an explicit response-model assumption requiring standards and matrix checks. Color drift, reagent limitation, mixing dead time, phosphate/organic interference, scattering and wavelength/path-length effects are not mechanistically modeled.

[Belton et al. (2010)](https://pmc.ncbi.nlm.nih.gov/articles/PMC3332053/) reports 0.42 and 0.03 min⁻¹ in its 30 mM SCC-derived condensing system at pH 6.8; these are context-specific complexation rates. Its interpretation of the slower population as trimers relies on complementary evidence, not a universal exponential-to-species mapping. Its methods use acidic ammonium molybdate, and the blue method allows 15 minutes before reduction. SilicaLab's 410 nm and 30-minute workflow is the user's proposed assay, not a claim that those rates were calibrated at that wavelength in the user's matrix. Default slope, baseline, dilution, noise and populations are SYNTHETIC settings.

`C_detected(t)=Σ C_i(1−exp(−k_i t))`; `C_eventual=Σ C_i`. For an independent digested total T, differences are `T−C_detected(window)` and `T−C_eventual`. The first includes both slowly responding material and material with no response; the second depends on fitted asymptotes. Neither is a definitive non-reactive molecular population. Both remain unavailable when T is unknown. Forward mode may assign a known hypothetical non-reactive pool, but inverse fitting cannot identify it from absorbance alone.

Forward calculations evaluate endpoints at 1, 5, 10, 15, 20 and 30 minutes only when they lie within the simulated duration. Fits report endpoints only within the measured time domain. Eventual response is explicitly extrapolated. Gaussian noise uses a recorded seed; all generated rows are labeled SYNTHETIC.

## Fit constraints, diagnostics and uncertainty

One or two components are supported; additional components are intentionally unavailable until identifiability is established. Fit amplitudes are nonnegative. Fixed-rate mode uses user-calibrated rates. Variable-rate mode optimizes log rates inside explicit bounds with multiple deterministic starting points, then orders components by decreasing rate. The optimizer is SLSQP with a linear sum-amplitude constraint when T is supplied. Total digestion is currently treated as exact; its uncertainty is not propagated. Without T, a broad numerical amplitude cap limits pathological runaway fits and must not be interpreted as a physical total.

Residuals are observed−fitted absorbance. RMSE, MAE, mean residual, R² and AICc are reported. AICc comparisons are meaningful only on the same observations and error assumptions; a smaller value does not establish a molecular assignment. Replicates are fitted separately and compared descriptively, not pooled as independent time points or ranked statistically.

Approximate covariance is `(JᵀJ)^−1 SSE/(N−p)` using a finite-difference Jacobian and pseudoinverse. Concentration standard errors and Student-t 95% intervals are local, conditional quantities; variable log-rate errors are transformed by the delta method. The scaled Jacobian condition number flags near-dependent columns. Intervals are withheld at active concentration/total/rate bounds or condition number >1e5. Components with intervals including zero or large rate uncertainty are flagged unresolved. Short windows and missing t=0 receive explicit warnings. These are diagnostic heuristics, not a validated assay detection limit or guaranteed confidence coverage. Calibration, dilution, fixed-rate uncertainty and correlated measurement errors are excluded.

Calibration uses ordinary least squares on `standard_mg_L,absorbance`, requires at least three observations and two distinct concentrations, and rejects nonpositive slopes. Records include standard data, slope/intercept SE, residual RMSE, concentration range, ID and user method notes. Standards must represent complete response in matched optical/reagent conditions. Browser storage is local to origin; export the calibration library JSON for durable transfer.

## Experimental exchange format

CSV requires `assay_time_min,absorbance`. Optional `sample_id,replicate` identify traces; times must increase within each trace. Additional columns survive export. Recommended metadata:

`sample_age_h,wavelength_nm,calibration_id,total_recoverable_mg_L,dilution,pH,temperature_C,ionic_mol_kg,product,dose_mg_L,particle_diameter_nm,turbidity_NTU,instrument,analytical_method,absorbance_uncertainty,data_kind`.

Use sample IDs that identify a single aging condition. Sample age, wavelength, calibration ID, total, dilution and data kind must be constant within each trace. CSV total and dilution override global inputs per trace. Missing metadata stays unknown; no water chemistry is inferred. Measurement uncertainties are preserved but current fitting is unweighted. JSON exports preserve settings, fitted parameters, warnings and raw observations. No instrument control is implemented.

## Literature boundaries and next quantitative work

The following primary sources were checked to scope future physics; no metal or deposition coefficients were inferred from their abstracts:

- [Coradin, Eglin and Livage (2004)](https://doi.org/10.1155/2004/356207): assay procedures and interfering inorganic/organic species matter; accessible abstract and bibliography verified, full method not retrieved here.
- [Yao et al. (2023)](https://par.nsf.gov/servlets/purl/10513267): *Antiscalants for mitigating silica scaling in membrane desalination: Effects of molecular structure and membrane process*, Water Research 246, 120701. Primary article available; membrane-process dependence supports separate static and membrane endpoints.
- [Kaneda et al. (2025)](https://pubs.acs.org/doi/10.1021/acs.est.5c05400): *Kinetics of Silica Polymerization on Functionalized Surfaces: Implications for Reverse Osmosis Membranes*, ES&T 59, 19037–19046. Abstract and SI description verified; surface chemistry and calcium effects motivate a separate deposition engine.
- [Si–Al scaling study (2025)](https://doi.org/10.1016/j.memsci.2025.123692): *Unravelling pH-dependent formation and deposition mechanisms of Si–Al complex scale in reverse osmosis systems*, Journal of Membrane Science 718, 123692. Abstract/highlights verified; homogeneous interaction is not equivalent to surface deposition.
- [Hater et al. (2011)](https://www.deswater.com/DWT_articles/TDWT_I_31_01-03_tfja/TDWT_A_10514255/TDWT_A_10514255_O.pdf): *Silica scaling on reverse osmosis membranes—Investigation and new test methods*, DWT 31, 326–330. Operational silica fractions and membrane tests depend on cations and pH.
- [Pipich et al. (2021)](https://pubmed.ncbi.nlm.nih.gov/34070912/): *Silica Fouling in Reverse Osmosis Systems—Operando Small-Angle Neutron Scattering Studies*, Membranes 11, 413, DOI 10.3390/membranes11060413. Metadata/abstract verified; direct spatial observations are relevant to a future membrane model.
- [CONTRABASS D2.1](https://www.contrabass-msca.eu/wp-content/uploads/2025/12/D2.1-CONTRABASS-SiO2%E2%80%93CaO%E2%80%93Al2O3%E2%80%93CO2%E2%80%93H2O-system-speciation.pdf), sections 6.1 and 8: effective equilibrium framework and PHREEQC-ready parameterization. Downloaded Zenodo v1 files are archived with verified published MD5 and recorded SHA256 checksums, CC BY 4.0 attribution to Jeswin Jiji and Christophe Labbez. Exact source files are preserved; numerical constants are adapted into Python.

Next work requires full Scott corrigendum, a consistent molality/activity/temperature implementation, an independent PHREEQC reproduction, actual timed assay standards and matrix controls, and independent experiments. Molecular kinetics, particle size distributions, metal interactions, membrane deposition and RO hydraulics remain separate roadmap work. No virtual result proves that prior product evaluations were wrong.
