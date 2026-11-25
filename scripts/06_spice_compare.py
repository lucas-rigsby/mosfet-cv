"""Phase 6: SPICE model capacitances vs 1D physics model (vs datasheet if digitized).

Runs spice/cap_sweep.cir with ngspice (brew install ngspice) and overlays.
"""
import shutil
import subprocess
import sys

import numpy as np

from _common import DIGITIZED, ROOT, VENDOR, save
from mosfetcv import analytical as an
from mosfetcv.extraction import load_digitized
from mosfetcv.plotting import SERIES, fig, legend_below, log_axis_plain

if shutil.which("ngspice") is None:
    sys.exit("ngspice not found - on macOS: brew install ngspice")
subprocess.run(["ngspice", "-b", "cap_sweep.cir"], cwd=ROOT / "spice", check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
d = np.loadtxt(ROOT / "data" / "spice_caps.txt", skiprows=1)
V_sp, sp = d[:, 1], {"C_iss": d[:, 2], "C_oss": d[:, 3], "C_rss": d[:, 4]}

V = np.linspace(0, 40, 400)
model = an.dmos_capacitances(V, an.DMOSParams())

f, ax = fig()
for key, c in zip(("C_iss", "C_oss", "C_rss"), SERIES):
    lab = key.replace("C_", "$C_{") + "}$"
    ax.plot(V, model[key] * 1e12, color=c, label=f"{lab} 1D model")
    ax.plot(V_sp, sp[key] * 1e12, ls="--", lw=1, color=c, label=f"{lab} SPICE")
    p = DIGITIZED / f"2n7000_{VENDOR}_{key[2:]}.csv"
    if p.exists():
        vx, cy = load_digitized(p)
        ax.plot(vx, cy, "o", ms=3, mfc="none", color=c)
ax.set_yscale("log")
log_axis_plain(ax)
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
legend_below(ax, ncol=2, note="Both models still use unfitted starting values")
save(f, "fig_spice_vs_model")
