"""Explicit silica concentration units.

Internal basis everywhere in SilicaLab: mg/L expressed as SiO2.
"mg/L as Si" counts only the silicon mass; the same amount of silica is
60.0843/28.0855 = 2.1393 times larger when expressed as SiO2.
mmol/L counts moles of silicon atoms (equal to moles of SiO2 units).

The kinetic engine further treats mg/L as numerically equal to mg/kg water
(dilute-solution approximation, disclosed in SCIENCE_V10.md).
"""
import math

MW_SIO2 = 60.0843  # g/mol (= mg/mmol)
MW_SI = 28.0855    # g/mol

# factor converting 1 unit of X into mg/L as SiO2
UNITS = {
    'mg/L SiO2': 1.0,
    'mg/L Si': MW_SIO2 / MW_SI,
    'mmol/L': MW_SIO2,
}
LABELS = {
    'mg/L SiO2': 'mg/L as SiO₂',
    'mg/L Si': 'mg/L as Si',
    'mmol/L': 'mmol/L Si',
}


def check_unit(unit):
    if unit not in UNITS:
        raise ValueError(f'Unknown silica unit {unit!r}. Choose one of: {", ".join(UNITS)}.')
    return unit


def to_sio2(value, unit):
    """Convert a concentration in `unit` to mg/L as SiO2."""
    check_unit(unit)
    value = float(value)
    if not math.isfinite(value):
        raise ValueError('Silica concentration must be a finite number.')
    return value * UNITS[unit]


def from_sio2(value, unit):
    """Convert mg/L as SiO2 to `unit`. None passes through."""
    check_unit(unit)
    return None if value is None else float(value) / UNITS[unit]
