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


def _rel_std(res, names):
    dof = max(res.fun.size - res.x.size, 1)
    try:
        cov = np.linalg.inv(res.jac.T @ res.jac) * np.sum(res.fun**2) / dof
        return dict(zip(names, np.sqrt(np.diag(cov))))
    except np.linalg.LinAlgError:
        return dict.fromkeys(names, np.inf)


def fit_decomposed(V_DS, C_iss, C_oss, C_rss, t_ox: float = 50e-9, gd_vmax: float = 1.0):
    """Fit each physical capacitance on its own (preferred over fit_dmos).

    Splits the datasheet curves into C_gs, C_gd, C_ds (decompose_datasheet)
    and fits each with the model that belongs to it:

    * C_gd = C_rss -> gate oxide over the drift region in series with its
      depletion layer (analytical.cgd_overlap, V_FB = 0): free A_ov, N_D,
      fitted ONLY for V_DS <= gd_vmax. Above that, real devices lose C_gd
      faster than any single-doping 1D model allows, because the JFET region
      between body wells pinches off [shenai1991]; `gd_excess_25V` reports how
      far the 1D fit overshoots at 25 V. Even below gd_vmax only A^2*N_D is
      well determined once the surface is depleted, so N_D depends on the
      assumed t_ox - report a range over plausible t_ox, never one number.
    * C_ds = C_oss - C_rss -> empirical graded junction C_j0/(1+V/V_j)^m
      (analytical.spice_junction_capacitance), all three free. Also reports
      the rms error of an abrupt 1D junction (m = 0.5, V_j = V_bi ~ 0.75 V)
      [sze2007] for comparison.
    * C_gs = C_iss - C_rss -> constant; mean and spread reported.

    Residuals are log ratios; *_rel_std are 1-sigma relative uncertainties.
    """
    from .analytical import cgd_overlap, spice_junction_capacitance

    V = np.asarray(V_DS, dtype=float)
    parts = decompose_datasheet(C_iss, C_oss, C_rss)
    out = {"V": V, "parts": parts, "t_ox": t_ox, "gd_vmax": gd_vmax}

    # --- C_gd, low-voltage window only ---
    w = V <= gd_vmax
    if w.sum() < 3:
        raise ValueError(f"need >= 3 points with V_DS <= gd_vmax = {gd_vmax} V; data start at {V.min():.2f} V")
    Vw, Cw = V[w], parts["C_gd"][w]

    def r_gd(v):
        return np.log(cgd_overlap(Vw, np.exp(v[0]), t_ox, np.exp(v[1])) / Cw)
    A0 = Cw[0] * t_ox / 3.45e-11
    res = least_squares(r_gd, np.log([1.2 * A0, 5e21]), bounds=(np.log([1e-10, 1e20]), np.log([1e-5, 1e24])))
    out["A_ov"], out["N_D"] = np.exp(res.x)
    out["gd_rms"] = float(np.sqrt(np.mean(res.fun**2)))
    out["gd_rel_std"] = _rel_std(res, ["A_ov", "N_D"])
    out["C_gd_fit"] = cgd_overlap(V, out["A_ov"], t_ox, out["N_D"])
    out["gd_excess_25V"] = float(np.interp(25.0, V, out["C_gd_fit"]) / np.interp(25.0, V, parts["C_gd"]))

    # --- C_ds: empirical graded junction ---
    def r_ds(v):
        return np.log(spice_junction_capacitance(V, np.exp(v[0]), v[1], v[2]) / parts["C_ds"])
    res = least_squares(r_ds, [np.log(parts["C_ds"][0]), 1.0, 0.5],
                        bounds=([np.log(1e-13), 0.1, 0.05], [np.log(1e-8), 20.0, 0.95]))
    out["C_j0"], out["V_j"], out["m"] = np.exp(res.x[0]), res.x[1], res.x[2]
    out["ds_rms"] = float(np.sqrt(np.mean(res.fun**2)))
    out["ds_rel_std"] = _rel_std(res, ["C_j0", "V_j", "m"])
    out["C_ds_fit"] = spice_junction_capacitance(V, out["C_j0"], out["V_j"], out["m"])

    def r_abrupt(v):
        return np.log(spice_junction_capacitance(V, np.exp(v[0]), 0.75, 0.5) / parts["C_ds"])
    res = least_squares(r_abrupt, [np.log(parts["C_ds"][0])])
    out["ds_abrupt_rms"] = float(np.sqrt(np.mean(res.fun**2)))

    # --- C_gs: constant ---
    out["C_gs_mean"] = float(np.mean(parts["C_gs"]))
    out["C_gs_spread"] = float(np.std(parts["C_gs"]) / out["C_gs_mean"])
    return out
