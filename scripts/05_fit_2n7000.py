"""Phase 4: fit the lumped DMOS model to digitized 2N7000 curves
[onsemi_2n7000], [philips_2n7000]; BV check per [baliga2019].

Needs data/digitized/2n7000_<vendor>_{iss,oss,rss}.csv (V_DS [V], C [pF]).
Usage: python scripts/05_fit_2n7000.py [vendor] [t_ox_nm]
"""
import sys

import numpy as np

from _common import DIGITIZED, save
from mosfetcv import analytical as an
from mosfetcv.extraction import decompose_datasheet, fit_dmos, load_digitized, resample
from mosfetcv.plotting import SERIES, fig, legend_below, log_axis_plain

vendor = sys.argv[1] if len(sys.argv) > 1 else "onsemi"
t_ox = float(sys.argv[2]) * 1e-9 if len(sys.argv) > 2 else 50e-9

curves = {}
for k in ("iss", "oss", "rss"):
    p = DIGITIZED / f"2n7000_{vendor}_{k}.csv"
    if not p.exists():
        sys.exit(f"missing {p.name} - see data/README.md")
    curves[k] = load_digitized(p, y_scale=1e-12)

lo = max(v[0].min() for v in curves.values())
hi = min(v[0].max() for v in curves.values())
V = np.linspace(lo, hi, 80)  # keep low V_DS: that is where area and doping separate
targets = {f"C_{k}": resample(*curves[k], V) for k in curves}

fit, res = fit_dmos(V, targets, fixed_tox=t_ox)
print(f"--- {vendor} 2N7000, t_ox fixed at {t_ox*1e9:.0f} nm ---")
for name in ("A_gs", "A_ov", "A_j"):
    print(f"{name:10s} = {getattr(fit, name)*1e6:.4f} mm^2 (effective)  +/-{100*res.rel_std[name]:.0f}%")
print(f"N_D drift  = {fit.N_D_drift*1e-6:.3e} cm^-3  +/-{100*res.rel_std['N_D_drift']:.0f}%")
print(f"BV check   = {an.breakdown_voltage_parallel_plane(fit.N_D_drift):.0f} V parallel-plane (datasheet V_(BR)DSS = 60 V)")
print(f"rms log-error = {np.sqrt(np.mean(res.fun**2)):.3f}")

phys = decompose_datasheet(targets["C_iss"], targets["C_oss"], targets["C_rss"])
model = an.dmos_capacitances(V, fit)
f, ax = fig()
for key, c in zip(("C_iss", "C_oss", "C_rss"), SERIES):
    ax.plot(V, targets[key] * 1e12, "o", ms=3, mfc="none", color=c)
    ax.plot(V, model[key] * 1e12, color=c, label=key.replace("C_", "$C_{") + "}$")
ax.set_yscale("log")
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
log_axis_plain(ax)
legend_below(ax, note=f"Markers: {vendor} datasheet; lines: fit")
save(f, f"fig_fit_2n7000_{vendor}")
np.savetxt(DIGITIZED.parent / f"fit_{vendor}.csv",
           np.column_stack([V, phys["C_gs"], phys["C_gd"], phys["C_ds"]]),
           delimiter=",", header="V_DS,C_gs,C_gd,C_ds (F) from datasheet decomposition")
