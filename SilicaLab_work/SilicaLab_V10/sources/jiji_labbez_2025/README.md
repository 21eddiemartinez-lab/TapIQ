# Silicate pK_eff(I) Database and PHREEQC LogK Generator

This repository provides:
- Fitted effective dissociation constants pK_eff(I) for silicate oligomers
  (monomers to tetramers) over the range 0 < I < 2 M.
- Oligomerization constants for (dimer, linear trimer, cyclic trimer, cyclic tetramer).
- A standalone Python script (`pkeff_generator.py`) that:
  - Prompts the user for an ionic strength I
  - Computes pK_eff(I) using the fitted parameters
  - Combines deprotonation and oligomerization reactions into a single PHREEQC-ready logK file

## Usage
Run the script:

    python pkeff_generator.py

Enter an ionic strength when prompted, e.g.:

    Ionic strength (M): 0.6

This generates:

    logK_I_0.6.dat

which can be included directly in a PHREEQC database.

## Files
- pkeff_generator.py — main utility script
- parameter_file.dat — parameters for pK_eff(I) deprotonation fits.
- oligomerization_constant.dat — oligomerization constants for dimer, trimer (lin/cyc), tetramer(cyc).



