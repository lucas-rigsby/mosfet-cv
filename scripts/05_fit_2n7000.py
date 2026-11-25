"""Phase 4: extract 2N7000 parameters from datasheet capacitance curves
[onsemi_2n7000] (default), [microchip_2n7000], [philips_2n7000]; BV check per
[baliga2019].

Method: extraction.fit_decomposed - split C_iss/C_oss/C_rss into C_gs, C_gd,
C_ds and fit each with its own model. Drift doping is only determined
together with the oxide thickness, so it is reported over a range of t_ox.
The older joint fit (extraction.fit_dmos) is printed for comparison: on real
data it fails.

Needs data/digitized/2n7000_<vendor>_{iss,oss,rss}.csv (V_DS [V], C [pF]).
Usage: python scripts/05_fit_2n7000.py [vendor] [t_ox_nm for the figure, default 65]
"""
import sys

import numpy as np

from _common import DIGITIZED, VENDOR, save
from mosfetcv import analytical as an
from mosfetcv.extraction import fit_decomposed, fit_dmos, load_digitized, resample
from mosfetcv.plotting import INK_2, SERIES, fig, legend_below, log_axis_plain

vendor = sys.argv[1] if len(sys.argv) > 1 else VENDOR
t_fig = float(sys.argv[2]) * 1e-9 if len(sys.argv) > 2 else 65e-9   # BV_pp reaches 60 V near 60 nm (onsemi)
T_OX_RANGE = (30e-9, 40e-9, 50e-9, 60e-9, 70e-9)   # plausible gate oxides for a +/-20 V gate rating

curves = {}
for k in ("iss", "oss", "rss"):
    p = DIGITIZED / f"2n7000_{vendor}_{k}.csv"
    if not p.exists():
        sys.exit(f"missing {p.name} - see data/README.md")
    curves[k] = load_digitized(p, y_scale=1e-12)

lo = max(v[0].min() for v in curves.values())
hi = min(v[0].max() for v in curves.values())
V = np.unique(np.concatenate([np.linspace(lo, 2, 30), np.linspace(2, hi, 40)]))
# C_gd is fitted where the 1D model holds (V_DS <= 1 V). Curves that start at
# ~1 V (onsemi Fig. 9) have no such region: use the first volt of data and
# treat the doping as indicative only - the JFET effect already acts there.
GD_VMAX = 1.0 if lo < 0.5 else lo + 1.0
if GD_VMAX > 1.0:
    print(f"NOTE: {vendor} data start at {lo:.2f} V; C_gd fitted over {lo:.2f}-{GD_VMAX:.2f} V - N_D is indicative only")
C = {k: resample(*curves[k], V) for k in curves}

r = fit_decomposed(V, C["iss"], C["oss"], C["rss"], t_ox=t_fig, gd_vmax=GD_VMAX)
print(f"=== {vendor} 2N7000: decomposed fit ===")
print(f"C_gs = {r['C_gs_mean']*1e12:.1f} pF, constant to {100*r['C_gs_spread']:.1f}% (std) over {V[0]:.2f}-{V[-1]:.0f} V")
print(f"C_ds: empirical C_j0 = {r['C_j0']*1e12:.1f} pF, V_j = {r['V_j']:.2f} V, m = {r['m']:.2f}  "
      f"rms {100*r['ds_rms']:.1f}%  (abrupt 1D junction, V_bi = 0.75 V: rms {100*r['ds_abrupt_rms']:.1f}%)")
print(f"C_gd: 1D oxide+depletion model fitted for V_DS <= {r['gd_vmax']:.1f} V; drift doping vs assumed oxide:")
print("   t_ox    N_D drift [cm^-3]     A_ov eff. [mm^2]   rms    BV_pp [V]   1D C_gd / data at 25 V")
rows = []
for t in T_OX_RANGE:
    q = fit_decomposed(V, C["iss"], C["oss"], C["rss"], t_ox=t, gd_vmax=GD_VMAX)
    bv = an.breakdown_voltage_parallel_plane(q["N_D"])
    rows.append((t * 1e9, q["N_D"] * 1e-6, q["gd_rel_std"]["N_D"], q["A_ov"] * 1e6, q["gd_rms"], bv, q["gd_excess_25V"]))
    print(f"  {t*1e9:3.0f} nm  {q['N_D']*1e-6:.2e} +/-{100*q['gd_rel_std']['N_D']:3.0f}%   {q['A_ov']*1e6:.3f}"
          f"            {100*q['gd_rms']:.1f}%   {bv:5.0f}        {q['gd_excess_25V']:.1f}x")
print("   (BV_pp = parallel-plane breakdown; the datasheet guarantees BV_DSS >= 60 V, and junction")
print("    curvature puts real breakdown below BV_pp, so BV_pp should come out at or above ~60 V)")

jt, jres = fit_dmos(V, {f"C_{k}": C[k] for k in C}, fixed_tox=t_fig)
print(f"(old joint fit_dmos for comparison: N_D = {jt.N_D_drift*1e-6:.1e} cm^-3 +/-{100*jres.rel_std['N_D_drift']:.0f}%"
      f" - unreliable)")

np.savetxt(DIGITIZED.parent / f"fit_{vendor}_doping_vs_tox.csv", np.array(rows), delimiter=",", fmt="%.4g",
           header="t_ox [nm], N_D [cm^-3], N_D rel std, A_ov [mm^2], rms log err (V<=gd_vmax), BV_pp [V], C_gd fit/data at 25 V")
np.savetxt(DIGITIZED.parent / f"fit_{vendor}.csv",
           np.column_stack([V, r["parts"]["C_gs"], r["parts"]["C_gd"], r["parts"]["C_ds"], r["C_gd_fit"], r["C_ds_fit"]]),
           delimiter=",", header=f"V_DS, C_gs, C_gd, C_ds (datasheet, F), C_gd_fit, C_ds_fit (F); t_ox = {t_fig*1e9:.0f} nm")

f, ax = fig()
parts, w = r["parts"], V <= r["gd_vmax"]
ax.plot(V, parts["C_gs"] * 1e12, "o", ms=2.5, mfc="none", color=SERIES[0])
ax.plot(V, np.full_like(V, r["C_gs_mean"]) * 1e12, color=SERIES[0], label="$C_{gs}$ (constant)")
ax.plot(V, parts["C_ds"] * 1e12, "o", ms=2.5, mfc="none", color=SERIES[1])
ax.plot(V, r["C_ds_fit"] * 1e12, color=SERIES[1], label="$C_{ds}$ graded-junction fit")
ax.plot(V, parts["C_gd"] * 1e12, "o", ms=2.5, mfc="none", color=SERIES[2])
ax.plot(V[w], r["C_gd_fit"][w] * 1e12, color=SERIES[2], label=f"$C_{{gd}}$ 1D fit ($V_{{DS}}\\leq${r['gd_vmax']:.1f} V)")
ax.plot(V[~w], r["C_gd_fit"][~w] * 1e12, color=SERIES[2], ls="--", lw=1, label="$C_{gd}$ 1D fit, extrapolated")
ax.set_yscale("log")
log_axis_plain(ax)
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
legend_below(ax, ncol=2, note=f"Markers: {vendor} datasheet, split into parts; $t_{{ox}}$ = {t_fig*1e9:.0f} nm")
ax.annotate(f"1D model overshoots {r['gd_excess_25V']:.1f}x at 25 V", xy=(25, np.interp(25, V, r["C_gd_fit"]) * 1e12),
            xytext=(14, 9), fontsize=6.5, color=INK_2, arrowprops=dict(arrowstyle="-", color=INK_2, lw=0.6))
save(f, f"fig_fit_2n7000_{vendor}")
