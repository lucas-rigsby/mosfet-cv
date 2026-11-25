"""Phases 3-4: get device parameters back out of C-V data.

* doping_profile_from_cv  - differential C-V profiling [schroder2006,
                            chapter on carrier and doping density]:
      N(W) = 2 / (q eps A^2 d(1/C^2)/dV),   W = eps A / C
  valid for a one-sided junction (or MOS in depletion) at reverse bias.
* decompose_datasheet     - C_iss/C_oss/C_rss -> C_gs, C_gd, C_ds.
* fit_dmos                - least-squares fit of DMOSParams to digitized curves.
* load_digitized          - read a WebPlotDigitizer [webplotdigitizer] CSV export.

Least-squares fitting uses scipy.optimize.least_squares [scipy2020].
Extracting power-MOSFET capacitance-model parameters from datasheet-style
C-V data has precedent in [scott1991] and [budihardjo1995].
"""
from __future__ import annotations

from dataclasses import fields, replace
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from .analytical import DMOSParams, dmos_capacitances
from .constants import eps_si, q


def load_digitized(path: str | Path, x_scale: float = 1.0, y_scale: float = 1.0):
    """Load a two-column CSV (x, y) as exported by WebPlotDigitizer.

    Lines starting with '#' are ignored. Rows are sorted by x.
    Typical use: load_digitized("data/digitized/2n7000_onsemi_crss.csv", y_scale=1e-12)
    to turn pF into F.
    """
    data = np.loadtxt(path, delimiter=",", comments="#", ndmin=2)
    data = data[np.argsort(data[:, 0])]
    return data[:, 0] * x_scale, data[:, 1] * y_scale


def doping_profile_from_cv(V_R, C, area: float, eps: float = eps_si, smooth: int = 0):
    """Differential C-V doping profile.

    V_R  : reverse bias [V] (monotonic)
    C    : total capacitance [F]
    area : junction area [m^2]; if unknown, pass 1.0 and read the result as
           N*A^2 / W/A (the shape is still meaningful)
    smooth : optional moving-average window (points) applied to 1/C^2 before
             differentiating - digitized data is noisy.
    Returns (W [m], N [m^-3]).
    """
    V = np.asarray(V_R, dtype=float)
    Cp = np.asarray(C, dtype=float) / area
    y = 1.0 / Cp**2
    if smooth and smooth > 1:
        k = np.ones(smooth) / smooth
        y = np.convolve(np.pad(y, smooth // 2, mode="edge"), k, mode="valid")[: V.size]
    dy = np.gradient(y, V)
    W = eps / Cp
    N = 2.0 / (q * eps * dy)
    return W, N


def decompose_datasheet(C_iss, C_oss, C_rss) -> dict:
    """Datasheet combinations -> physical capacitances (same V_DS grid)."""
    C_iss, C_oss, C_rss = (np.asarray(a, dtype=float) for a in (C_iss, C_oss, C_rss))
    return {"C_gd": C_rss, "C_gs": C_iss - C_rss, "C_ds": C_oss - C_rss}


def resample(x_src, y_src, x_new):
    """Interpolate digitized curves onto a common grid (log-y interpolation)."""
    return np.exp(np.interp(x_new, x_src, np.log(y_src)))


_LOG_PARAMS = ("A_gs", "A_ov", "A_j", "N_D_drift", "N_A_body")

# Physically plausible search box (SI). Keeps the optimiser out of the
# A <-> sqrt(N) degenerate valley (see fit_dmos docstring).
BOUNDS = {
    "A_gs": (1e-10, 1e-5), "A_ov": (1e-10, 1e-5), "A_j": (1e-10, 1e-5),
    "N_D_drift": (1e20, 1e24), "N_A_body": (1e21, 1e25),
    "t_ox": (5e-9, 200e-9), "V_FB_ov": (-1.5, 1.5),
}


def fit_dmos(V_DS, targets: dict, p0: DMOSParams | None = None,
             free=("A_gs", "A_ov", "A_j", "N_D_drift"), fixed_tox: float | None = None):
    """Fit DMOSParams to datasheet curves.

    V_DS    : bias grid [V]
    targets : any of {"C_iss", "C_oss", "C_rss"} -> arrays [F] on V_DS
    free    : parameter names to fit (area/doping fitted in log space)
    Residuals are relative (log ratio), so all curves weigh equally.

    Identifiability - say this in the report:
      * t_ox and areas trade off exactly (C = eps A / t_ox). Fix t_ox
        (fixed_tox) and call the areas "effective".
      * Deep in depletion C ~ A sqrt(qeps N / 2V), so area and doping only
        separate where the curve bends from the C_ox plateau to the
        depletion branch (low V_DS for C_rss). Digitize that region densely.
      * For a one-sided body-drain junction C_ds cannot separate A_j from
        N_D at all; N_D comes from C_rss.
    The returned result carries `rel_std`: 1-sigma relative uncertainties
    from the Jacobian (rough, assumes independent residuals).
    Returns (fitted DMOSParams, scipy OptimizeResult).
    """
    p0 = p0 or DMOSParams()
    if fixed_tox is not None:
        p0 = replace(p0, t_ox=fixed_tox)
    names = list(free)
    valid = {f.name for f in fields(DMOSParams)}
    for nme in names:
        if nme not in valid:
            raise ValueError(f"unknown parameter {nme}")

    def pack(p):
        return np.array([np.log(getattr(p, k)) if k in _LOG_PARAMS else getattr(p, k) for k in names])

    def unpack(v):
        kw = {k: (np.exp(val) if k in _LOG_PARAMS else val) for k, val in zip(names, v)}
        return replace(p0, **kw)

    def resid(v):
        model = dmos_capacitances(V_DS, unpack(v))
        return np.concatenate([np.log(model[k] / np.asarray(t)) for k, t in targets.items()])

    lo = np.array([np.log(BOUNDS[k][0]) if k in _LOG_PARAMS else BOUNDS[k][0] for k in names])
    hi = np.array([np.log(BOUNDS[k][1]) if k in _LOG_PARAMS else BOUNDS[k][1] for k in names])
    x0 = np.clip(pack(p0), lo + 1e-9, hi - 1e-9)
    res = least_squares(resid, x0, bounds=(lo, hi), method="trf", x_scale="jac")
    dof = max(res.fun.size - res.x.size, 1)
    s2 = np.sum(res.fun**2) / dof
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * s2
        res.rel_std = dict(zip(names, np.sqrt(np.diag(cov))))   # log-params: ~relative
    except np.linalg.LinAlgError:
        res.rel_std = dict.fromkeys(names, np.inf)
    return unpack(res.x), res
