# Scientific changelog

## V0.10 — 2026-12-01

- New opening page `fate.html` organised as four steps; former opening page moved to `/advanced` unchanged.
- `units.py`: explicit SiO₂ / Si / mmol conversions (factor 60.0843/28.0855); unit selectors for starting water, measurements and calibration standards.
- `fate.py`: total vs initial reactive silica; mass accounting (total = reactive + converted + pre-existing non-reactive) at every aging time; seed ÷10/×10 range; support checks vs benchmark concentration/chemistry range and nearby literature runs; category status (input / predicted / inferred / unavailable / not modeled); assay-reading bounds; prediction-vs-measurement comparison without refitting.
- `assay.py`: `equivalent_fits` profile identifiability analysis; row-numbered CSV errors; calibration standard unit.
- Measurement lab: guided lesson, renamed "Assigned populations" to "Starting silica amounts (simulation inputs)", plain-language definitions, lesson demo noise 0.001 A (was 0), hand-off from fate page with explicit lower-bound assumption.
- Server: readable errors for missing inputs and invalid JSON; query strings ignored in routing; version 0.10.
- No change to kinetic, solubility or speciation physics; benchmark reproduces exactly; source data checksums unchanged.

## V0.9 — 2026-12-01

- Added separate kinetic molybdate forward simulation, one/two-component inverse fits, calibration library, replicate analysis, residuals, conditional uncertainty and independent-total constraints.
- Added six assay endpoints and an explicitly synthetic equal-endpoint/ranking-reversal demonstration.
- Added CSV metadata exchange and complete JSON exports; retained sample aging time separately from assay reaction time.
- Retrieved and checksum-verified Jiji/Labbez Zenodo v1 files. Replaced graph-read neutral formation constants with exact values. Preserved the V0.8 equilibrium implementation.
- Tightened integration, verified against an independent solver and analytical constant-area solution, and enforced exact initial mass to prevent roundoff-induced particle counts. Preserved V0.8 kinetics.
- Added whole-run benchmark diagnostics excluding initialization points, residual time series, chemical grouping and sensitivity. No new coefficient fitting or independent experimental validation.
- Fixed Windows SQLite connection lifetime. Added local V0.9 launcher and tested dependency record.
- Full Scott second corrigendum detail remains inaccessible. Physical kinetic coefficient set is still provisional; no unsupported values added.

### V0.9 local server fix
Threaded HTTP connections prevent browser preconnections from blocking requests. Scientific POST calculations remain serialized because LSODA is not reentrant. Restarted server and four HTTP tests passed.
