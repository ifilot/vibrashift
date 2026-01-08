"""
Physical constants and atomic masses used by Vibrashift.

Units are chosen to match VASP output and standard vibrational
analysis conventions.
"""

# ----------------------------------------------------------------------
# Atomic masses (amu)
# ----------------------------------------------------------------------

ATOMIC_MASSES = {
    # Hydrogen isotopes
    "H": 1.00784,
    "D": 2.01410,
    "T": 3.01605,

    # Light elements
    "C": 12.0107,
    "N": 14.0067,
    "O": 15.999,
    "F": 18.998403163,

    # Common metals
    "Ni": 58.6934,
    "Cu": 63.546,
    "Zn": 65.38,
    "Pd": 106.42,
    "Pt": 195.084,
}

# ----------------------------------------------------------------------
# Physical constants (SI unless noted)
# ----------------------------------------------------------------------

# Energy
EV_TO_J = 1.602176634e-19
J_TO_EV = 1.0 / EV_TO_J

# Length
ANGSTROM_TO_M = 1e-10

# Mass
AMU_TO_KG = 1.66053906660e-27

# Planck constant
H_PLANCK = 6.62607015e-34  # J s

# Speed of light
C_CM = 2.99792458e10  # cm / s

# ----------------------------------------------------------------------
# Derived constants
# ----------------------------------------------------------------------

TWO_PI = 2.0 * 3.141592653589793
