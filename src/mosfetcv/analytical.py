"""Phase 1: closed-form electrostatics in the depletion approximation.

Sources: MOS electrostatics, threshold voltage and depletion-approximation
C-V follow [sze2007] (MOS capacitor chapter) and [taur2009] (MOS capacitor
chapter); abrupt pn junction from [sze2007] (p-n junction chapter). The DMOS
capacitance decomposition (C_iss = C_gs + C_gd, C_oss = C_ds + C_gd,
C_rss = C_gd) is the standard datasheet definition [onsemi_2n7000],
[vishay_an608a]; the physical picture of C_gd as oxide in series with
drift-region depletion follows [shenai1991], [baliga2019].

Covers the three structures the project needs:

* MOS capacitor on a uniformly doped p-type substrate (the gate stack),
* abrupt pn junction (body-drain diode -> C_ds, and the varactor check),
* a lumped vertical-DMOS capacitance model (C_gs, C_gd, C_ds -> C_iss,
  C_oss, C_rss) for comparison with discrete-MOSFET datasheets.

All inputs and outputs are SI. Capacitances "per area" are F/m^2; anything
multiplied by an area is F.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .constants import Vt, eps_ox, eps_si, ni_si, q

# ---------------------------------------------------------------------------
# MOS capacitor (p-type substrate, NMOS gate)
# ---------------------------------------------------------------------------


def cox(t_ox: float, eps: float = eps_ox) -> float:
    """Oxide capacitance per area C'_ox = eps_ox / t_ox [F/m^2]."""
    return eps / t_ox


def fermi_potential(N: float, ni: float = ni_si) -> float:
    """Bulk Fermi potential magnitude phi_F = Vt ln(N/ni) [V]."""
    return Vt * np.log(N / ni)


def debye_length(N: float, eps: float = eps_si) -> float:
    """Extrinsic Debye length L_D = sqrt(eps Vt / (q N)) [m]."""
    return np.sqrt(eps * Vt / (q * N))


def depletion_width(psi_s, N: float, eps: float = eps_si):
    """W = sqrt(2 eps psi_s / (q N)) for band bending psi_s >= 0 [m]."""
    return np.sqrt(2.0 * eps * np.clip(psi_s, 0.0, None) / (q * N))


def max_depletion_width(N: float, eps: float = eps_si, ni: float = ni_si) -> float:
    """W_max at the onset of strong inversion (psi_s = 2 phi_F) [m]."""
    return depletion_width(2.0 * fermi_potential(N, ni), N, eps)


def body_factor(N: float, t_ox: float, eps: float = eps_si) -> float:
    """gamma = sqrt(2 q eps N) / C'_ox [V^0.5]."""
    return np.sqrt(2.0 * q * eps * N) / cox(t_ox)


def threshold_voltage(N_A: float, t_ox: float, V_FB: float = 0.0) -> float:
    """V_T = V_FB + 2 phi_F + gamma sqrt(2 phi_F) [V]."""
    two_phi = 2.0 * fermi_potential(N_A)
    return V_FB + two_phi + body_factor(N_A, t_ox) * np.sqrt(two_phi)


def surface_potential_depletion(V_G, N: float, t_ox: float, V_FB: float = 0.0):
    """Band bending psi_s(V_G) in depletion (no inversion charge).

    Solves V_G - V_FB = psi_s + gamma sqrt(psi_s) for sqrt(psi_s).
    Returns 0 for V_G <= V_FB (accumulation is not modelled here).
    """
    gamma = body_factor(N, t_ox)
    Vp = np.clip(np.asarray(V_G, dtype=float) - V_FB, 0.0, None)
    s = 0.5 * (-gamma + np.sqrt(gamma**2 + 4.0 * Vp))
    return s**2


def mos_field_profile(x, psi_s: float, N: float, eps: float = eps_si):
    """E(x) in the depleted semiconductor (x = 0 at the Si/SiO2 interface).

    Gauss's law on the uniform depletion charge -qN gives a field that falls
    linearly from E_s = qNW/eps at the surface to zero at x = W.
    """
    W = depletion_width(psi_s, N, eps)
    x = np.asarray(x, dtype=float)
    return np.where(x < W, q * N * (W - x) / eps, 0.0)


def mos_cv_depletion(V_G, N_A: float, t_ox: float, V_FB: float = 0.0, mode: str = "hf"):
    """Depletion-approximation C'(V_G) [F/m^2] for a p-substrate MOS capacitor.

    mode:
      "hf"   - high frequency: W pinned at W_max beyond threshold (C_min)
      "lf"   - low frequency: inversion layer responds, C -> C_ox above V_T
      "deep" - deep depletion: no inversion charge, W keeps growing
    The abrupt corners at V_FB and V_T are artefacts of the approximation;
    the Poisson solver (poisson1d.py) removes them.
    """
    V_G = np.asarray(V_G, dtype=float)
    Cox = cox(t_ox)
    psi = surface_potential_depletion(V_G, N_A, t_ox, V_FB)
    VT = threshold_voltage(N_A, t_ox, V_FB)
    if mode in ("hf", "lf"):
        psi = np.minimum(psi, 2.0 * fermi_potential(N_A))
    elif mode != "deep":
        raise ValueError("mode must be 'hf', 'lf' or 'deep'")
    W = depletion_width(psi, N_A)
    C = 1.0 / (1.0 / Cox + W / eps_si)
    C = np.where(V_G <= V_FB, Cox, C)
    if mode == "lf":
        C = np.where(V_G >= VT, Cox, C)
    return C


# ---------------------------------------------------------------------------
# Abrupt pn junction
# ---------------------------------------------------------------------------


def built_in_potential(N_A: float, N_D: float, ni: float = ni_si) -> float:
    """V_bi = Vt ln(N_A N_D / ni^2) [V]."""
    return Vt * np.log(N_A * N_D / ni**2)


def junction_depletion_width(V_R, N_A: float, N_D: float, eps: float = eps_si):
    """Total depletion width of an abrupt junction at reverse bias V_R [m]."""
    Vbi = built_in_potential(N_A, N_D)
    V = np.clip(Vbi + np.asarray(V_R, dtype=float), 0.0, None)
    return np.sqrt(2.0 * eps * V / q * (1.0 / N_A + 1.0 / N_D))


def junction_capacitance(V_R, N_A: float, N_D: float, area: float = 1.0, eps: float = eps_si):
    """C_j = area * eps / W(V_R). With area=1 this is C'_j [F/m^2]."""
    return area * eps / junction_depletion_width(V_R, N_A, N_D, eps)


def junction_field_profile(x, V_R: float, N_A: float, N_D: float, eps: float = eps_si):
    """E(x) across an abrupt junction; metallurgical junction at x = 0, p side x<0.

    Returns the magnitude of the field (it points n -> p).
    """
    W = junction_depletion_width(V_R, N_A, N_D, eps)
    xp = W * N_D / (N_A + N_D)
    xn = W * N_A / (N_A + N_D)
    x = np.asarray(x, dtype=float)
    E = np.zeros_like(x)
    p = (x >= -xp) & (x < 0)
    n = (x >= 0) & (x <= xn)
    E[p] = q * N_A * (x[p] + xp) / eps
    E[n] = q * N_D * (xn - x[n]) / eps
    return E


def spice_junction_capacitance(V_R, Cj0: float, Vj: float, m: float):
    """SPICE diode form C = Cj0 / (1 + V_R/Vj)^m (m = 0.5 abrupt, 1/3 linear)."""
    return Cj0 / (1.0 + np.asarray(V_R, dtype=float) / Vj) ** m


# ---------------------------------------------------------------------------
# Vertical DMOS lumped capacitance model
# ---------------------------------------------------------------------------


def cgd_overlap(V_DS, A_ov: float, t_ox: float, N_D: float, V_FB: float = 0.0):
    """Gate-drain capacitance of the gate overlapping the n- drift region [F].

    With V_GS = 0 the gate sits at -V_DS relative to the drift region, so the
    drift surface under the gate is an n-type MOS capacitor driven into
    depletion: C_gd = A_ov * (C'_ox in series with eps/W(V_DS)).

    Assumes deep depletion of the drift surface (no hole inversion layer).
    In a real DMOS, holes from the p-body can invert that surface and the
    neighbouring body wells pinch off the JFET region - a 2D effect that
    Phase 5 (TCAD) is for; 2D simulations showing this C_gd nonlinearity
    and its equivalent-circuit interpretation are in [shenai1991]. Expect
    this 1D model to over-predict C_rss at high V_DS.
    """
    Cox = cox(t_ox)
    V_drive = np.asarray(V_DS, dtype=float) + V_FB
    psi = surface_potential_depletion(V_drive, N_D, t_ox, 0.0)
    W = depletion_width(psi, N_D)
    C = 1.0 / (1.0 / Cox + W / eps_si)
    return A_ov * np.where(V_drive <= 0.0, Cox, C)


@dataclass
class DMOSParams:
    """Lumped geometry/doping for a vertical DMOS.

    The defaults are ILLUSTRATIVE ORDER-OF-MAGNITUDE VALUES, not 2N7000
    parameters. Phase 4 (extraction.fit_dmos) replaces them with values
    fitted to datasheet curves.
    """

    t_ox: float = 50e-9          # gate oxide [m]
    A_gs: float = 3.0e-8         # gate-over-source/body area [m^2]
    A_ov: float = 4.0e-8         # gate-over-drift (overlap) area [m^2]
    A_j: float = 1.5e-7          # body-drain junction area [m^2]
    N_D_drift: float = 1.0e22    # drift doping [m^-3] (1e16 cm^-3)
    N_A_body: float = 1.0e23     # p-body doping [m^-3] (1e17 cm^-3)
    V_FB_ov: float = 0.0         # flat-band voltage of gate over drift [V]


def dmos_capacitances(V_DS, p: DMOSParams | None = None) -> dict:
    """Terminal capacitances vs V_DS at V_GS = 0 [F].

    Returns C_gs, C_gd, C_ds and the datasheet combinations
    C_iss = C_gs + C_gd, C_oss = C_ds + C_gd, C_rss = C_gd.
    """
    p = p or DMOSParams()
    V_DS = np.asarray(V_DS, dtype=float)
    C_gs = np.full_like(V_DS, cox(p.t_ox) * p.A_gs)
    C_gd = cgd_overlap(V_DS, p.A_ov, p.t_ox, p.N_D_drift, p.V_FB_ov)
    C_ds = junction_capacitance(V_DS, p.N_A_body, p.N_D_drift, p.A_j)
    return {
        "C_gs": C_gs,
        "C_gd": C_gd,
        "C_ds": C_ds,
        "C_iss": C_gs + C_gd,
        "C_oss": C_ds + C_gd,
        "C_rss": C_gd,
    }


def breakdown_voltage_parallel_plane(N_D: float) -> float:
    """Parallel-plane avalanche breakdown of a one-sided abrupt Si junction [V].

    BV_pp = 5.34e13 * N_D^(-3/4), N_D in cm^-3, derived from Baliga's
    power-law impact-ionization coefficients [baliga2019, ch. 3]. Use it to
    sanity-check an extracted drift doping against the datasheet
    V_(BR)DSS = 60 V [onsemi_2n7000]. Real devices break down below the
    parallel-plane value because of junction curvature.
    """
    return 5.34e13 * (N_D * 1e-6) ** (-0.75)
