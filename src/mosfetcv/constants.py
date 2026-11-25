"""Physical constants and silicon material parameters.

Convention: everything inside the package is SI (m, m^-3, F, C, V).
Use the helpers at the bottom to convert from the cm-based units that
textbooks and datasheets use.
"""

q = 1.602176634e-19        # elementary charge [C]
k_B = 1.380649e-23         # Boltzmann constant [J/K]
eps0 = 8.8541878128e-12    # vacuum permittivity [F/m]

T = 300.0                  # default temperature [K]
Vt = k_B * T / q           # thermal voltage kT/q [V] (~25.85 mV)

eps_si = 11.7 * eps0       # silicon permittivity [F/m]
eps_ox = 3.9 * eps0        # SiO2 permittivity [F/m]

# Citation keys in [brackets] throughout the package refer to report/refs.bib;
# SOURCES.md maps every source to where it is used.
#
# Intrinsic carrier density of Si at 300 K: 9.65e9 cm^-3 [altermatt2003].
# Older texts use 1.0e10 or 1.45e10 - state which one you use in the report.
# eps_r(Si) = 11.7, eps_r(SiO2) = 3.9 [sze2007].
ni_si = 9.65e15            # [m^-3]


def thermal_voltage(T_kelvin: float) -> float:
    """kT/q at an arbitrary temperature [V]."""
    return k_B * T_kelvin / q


# ---- unit helpers -------------------------------------------------------
def per_cm3(x):
    """cm^-3 -> m^-3."""
    return x * 1e6


def to_per_cm3(x):
    """m^-3 -> cm^-3."""
    return x * 1e-6


def nm(x):
    """nm -> m."""
    return x * 1e-9


def um(x):
    """um -> m."""
    return x * 1e-6


def mm2(x):
    """mm^2 -> m^2."""
    return x * 1e-6


def to_fF_per_um2(c_per_area):
    """F/m^2 -> fF/um^2 (handy for comparing with IC PDK numbers)."""
    return c_per_area * 1e3


def to_pF(c):
    """F -> pF."""
    return c * 1e12
