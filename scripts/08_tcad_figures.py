"""Phase 5 figures from DEVSIM [sanchez2022] results (run tcad/*.py first):

fig_tcad_mos1d_check   1D DEVSIM vs mosfetcv.poisson1d LF C-V (cross-validation)
fig_tcad_dmos_caps     2D TCAD C_iss/C_oss/C_rss vs 1D lumped model (+ datasheet)
fig_tcad_depletion     depletion region at V_DS = 0, 5, 25 V

TCAD capacitances are per cm of half-cell length along the third dimension.
Scale: if digitized vendor curves exist, one scaling length is fitted to them
(least squares in log) - a fitting parameter, not a measured gate width; with
the half-pitch it implies the active area printed on the figure;
otherwise the width is set so C_iss(25 V) = 20 pF, the onsemi typical value
[onsemi_2n7000]. Default vendor: [onsemi_2n7000] (VENDOR in scripts/_common.py). Either way the SHAPE vs V_DS is the prediction, not the scale.
"""
import sys

import matplotlib.pyplot as plt
import matplotlib.tri as mtri
import numpy as np

from _common import DIGITIZED, ROOT, VENDOR, save
from mosfetcv.extraction import load_digitized
from mosfetcv.plotting import IEEE_2COL, INK, INK_2, SERIES, fig, legend_below, log_axis_plain, use_style

DATA = ROOT / "data"
if not (DATA / "tcad_dmos_caps.csv").exists():
    sys.exit("run python tcad/mos1d.py and python tcad/dmos_cell.py first")

# ---- 1D cross-check ----------------------------------------------------
if (DATA / "tcad_mos1d.csv").exists():
    V, C_dev, C_ref = np.loadtxt(DATA / "tcad_mos1d.csv", delimiter=",", unpack=True)
    Cox = C_ref.max()
    f, ax = fig()
    ax.plot(V, C_ref / Cox, color=SERIES[0], label="mosfetcv Poisson solver")
    ax.plot(V[::6], C_dev[::6] / Cox, "o", ms=3, mfc="none", color=SERIES[1], label="DEVSIM")
    ax.set_xlabel(r"Gate voltage $V_G$ (V)")
    ax.set_ylabel(r"$C'_{LF}/C'_{ox}$")
    ax.set_ylim(0, 1.05)
    ax.legend(loc="lower right")
    ax.set_title(r"Low-frequency C-V, $N_A=10^{17}$ cm$^{-3}$, $t_{ox}=10$ nm", loc="left")
    save(f, "fig_tcad_mos1d_check")

# ---- 2D capacitances ----------------------------------------------------
d = np.loadtxt(DATA / "tcad_dmos_caps.csv", delimiter=",")
Vt_, tc = d[:, 0], {"C_iss": d[:, 1], "C_oss": d[:, 2], "C_rss": d[:, 3]}
digitized = {k: DIGITIZED / f"2n7000_{VENDOR}_{k[2:]}.csv" for k in tc}
have_ds = all(p.exists() for p in digitized.values())
if have_ds:
    logs = []
    for k, p in digitized.items():
        vx, cy = load_digitized(p, y_scale=1e-12)
        logs.append(np.log(cy) - np.log(np.interp(vx, Vt_, tc[k])))
    width = float(np.exp(np.mean(np.concatenate(logs))))
    scale_note = f"fitted scaling length {width:.2f} cm"
else:
    width = 20e-12 / np.interp(25.0, Vt_, tc["C_iss"])
    scale_note = f"scaling length set by C_iss(25 V) = 20 pF: {width:.2f} cm"
# The width is a fitting parameter: the total length of half-cells along the
# third dimension. Times the half-pitch it implies an active area, which is
# the physically checkable number.
hdr = (DATA / "tcad_dmos_caps.csv").read_text().splitlines()[1]
half_pitch_um = float(hdr.split("HALF_PITCH =")[1].split("um")[0]) if "HALF_PITCH" in hdr else 6.0
area_mm2 = width * half_pitch_um * 1e-4 * 100       # cm * cm -> mm^2
scale_note += f" (active area {area_mm2:.2f} mm$^2$)"
print(scale_note)

f, ax = fig(aspect=0.8)
for k, c in zip(("C_iss", "C_oss", "C_rss"), SERIES):
    lab = k.replace("C_", "$C_{") + "}$"
    ax.plot(Vt_, tc[k] * width * 1e12, color=c, label=f"{lab} 2D TCAD")
    if have_ds:
        vx, cy = load_digitized(digitized[k])
        ax.plot(vx, cy, "o", ms=3, mfc="none", color=c)
ax.set_yscale("log")
log_axis_plain(ax)
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
legend_below(ax, ncol=3, note=scale_note + (f"; markers: {VENDOR} datasheet" if have_ds else ""))
save(f, "fig_tcad_dmos_caps")

# ---- depletion maps -----------------------------------------------------
snaps = sorted(DATA.glob("tcad_dmos_fields_*V.npz"), key=lambda p: float(p.stem.split("_")[-1][:-1]))
if snaps:
    use_style()
    f, axes = plt.subplots(1, len(snaps), figsize=(IEEE_2COL, 2.3), sharey=True)
    for ax, p in zip(np.atleast_1d(axes), snaps):
        z = np.load(p)
        x, y = z["x"] * 1e4, z["y"] * 1e4
        tri = mtri.Triangulation(x, y)
        depleted = ((z["n"] + z["p"]) < 0.1 * np.abs(z["N"])).astype(float)
        ax.tricontourf(tri, depleted, levels=[0.5, 1.5], colors=[SERIES[0]], alpha=0.35)
        ax.tricontour(tri, z["N"], levels=[0], colors=[INK], linewidths=0.8)
        hp, gate0, src, _ = z["geom"] if "geom" in z else (6.0, 1.6, 1.0, 6.0)   # older snapshots
        ax.plot([gate0, hp], [-0.05, -0.05], color=INK_2, lw=3, solid_capstyle="butt")
        ax.plot([0, src - 0.1], [0, 0], color=SERIES[1], lw=3, solid_capstyle="butt")
        ax.set_xlim(0, hp)
        ax.set_ylim(5.5, -0.3)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_title(f"$V_{{DS}}$ = {p.stem.split('_')[-1][:-1]} V", loc="left")
        ax.set_xlabel(r"$x$ ($\mu$m)")
    np.atleast_1d(axes)[0].set_ylabel(r"depth $y$ ($\mu$m)")
    f.suptitle("Shaded: depleted region; line: metallurgical junction; gray bar: gate; orange: source contact",
               fontsize=7, color=INK_2, x=0.01, ha="left")
    f.tight_layout()
    save(f, "fig_tcad_depletion")
