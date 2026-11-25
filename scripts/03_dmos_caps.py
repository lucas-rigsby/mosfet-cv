"""Fig: lumped DMOS C_iss/C_oss/C_rss vs V_DS, with datasheet points if digitized.

Looks for data/digitized/2n7000_<vendor>_{iss,oss,rss}.csv (V, pF).
"""
import numpy as np

from _common import DIGITIZED, save
from mosfetcv import analytical as an
from mosfetcv.extraction import load_digitized
from mosfetcv.plotting import SERIES, fig, legend_below, log_axis_plain

VENDOR = "onsemi"
V = np.linspace(0, 40, 400)
caps = an.dmos_capacitances(V, an.DMOSParams())  # illustrative defaults

f, ax = fig()
found = False
for key, c in zip(("C_iss", "C_oss", "C_rss"), SERIES):
    ax.plot(V, caps[key] * 1e12, color=c, label=key.replace("C_", "$C_{") + "}$")
    path = DIGITIZED / f"2n7000_{VENDOR}_{key[2:]}.csv"
    if path.exists():
        vx, cy = load_digitized(path)
        ax.plot(vx, cy, "o", ms=3, mfc="none", color=c)
        found = True
ax.set_yscale("log")
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
note = f"markers: {VENDOR} datasheet" if found else "illustrative parameters (not yet fitted)"
log_axis_plain(ax)
legend_below(ax, note=f"Lines: 1D model; {note}")
save(f, "fig_dmos_caps")
