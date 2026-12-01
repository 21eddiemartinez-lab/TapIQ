# V0.9 audit — concise findings

Implemented and tested on Windows, 2026-12-01. See SCIENCE_V09.md for equations, primary references, parameter sources and detailed limitations.

**Working additions:** forward kinetic molybdate simulation; constrained one/two-component fitting; fixed or fitted rates; baseline/dilution correction; independent-total constraint; finite-window versus eventual response; conditional uncertainty and identifiability flags; calibration records; replicate comparison; CSV/JSON export; endpoint timing comparison; whole-run benchmark diagnostics.

**Verified corrections:** exact neutral oligomer formation constants from Jiji/Labbez Zenodo v1 replace graph estimates; tighter bulk integration agrees with an independent solver; exact initial condition eliminates false particle counts from roundoff; SQLite connections close correctly on Windows. Original kinetics/speciation implementations remain separately available.

**Scientific benchmark:** 48 eligible literature blocks, 923 scored observations after excluding initialization points. Reference overall RMSE 111.124 mg/kg, MAE 65.380 mg/kg, bias −4.801 mg/kg. Original holdout RMSE 16.507; expanded evaluation RMSE 120.498 mg/kg. No coefficient refitting in V0.9. Tightening integration changes overall RMSE by less than 0.00005 mg/kg: numerical precision does not resolve model error.

**Evidence limits:** full second Scott corrigendum issue remains unresolved; bulk pKa/pKw are still fixed 25 °C approximations; mg/L≈mg/kg and simplified activity treatment remain; exact PHREEQC reproduction is pending. Molecular equilibrium is separate from aging kinetics. Particle geometry is conditional and not DLS. No deposited mass or metal-specific kinetics is predicted.

**Assay limits:** rates are assay-specific. No measured timed assay dataset was supplied. All provided new example data are SYNTHETIC. Population fit uncertainty is conditional on calibration, dilution, fixed rates and total; it excludes systematic effects. Absorbance alone cannot determine invisible silica. Analytical ranking differences do not demonstrate RO performance differences.

**Verification:** 51 automated tests passed; both frontend scripts passed JavaScript syntax checks. Actual Windows Edge interaction verified forward simulation, equal-15-minute endpoint comparison, transfer of synthetic data into fitting, fitted curves, and benchmark display. Original dataset files were checked byte-for-byte against the uploaded ZIP. Test log: test_results_v09.txt. Source data hashes: source_data_integrity.json.

**Next evidence needed:** full corrigendum; consistent temperature/molality/activity model; independent PHREEQC comparison; actual standards and timed assay traces with blank, dilution, mixing and matrix controls. Long-term molecular kinetics, population balance, metal, membrane and hydraulic engines are not represented as completed work.

**Launcher:** OPEN_SILICALAB_V09.bat was executed successfully on Windows using the prepared local environment. The resulting live HTTP server returned V0.9, the updated molecular constants and exact zero initial particle mass.
