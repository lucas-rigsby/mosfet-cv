"""Phase 6: the spice/ decks with each available 2N7000 model [ngspice47].

1. C_iss/C_oss/C_rss vs V_DS (cap_sweep.cir) against the onsemi datasheet
   curves -> figs/fig_spice_models_caps
2. Common-source stage (cs_amp.cir) with gain ~10 at V_DS = 2 V and 25 V:
   SPICE f_-3dB vs the Miller estimate 1/(2 pi R_sig (C_gs + C_gd (1 + A_v)))
   [razavi2017] using the same model's own C_gs, C_gd at that V_DS.
3. Resistive switching (switching.cir) vs the datasheet's t_on, t_off <= 10 ns.
4. Gate charge (gate_charge.cir: V_DD = 25 V, R_L = 50 Ohm -> I_D = 500 mA)
   vs onsemi Fig. 10 at the same conditions -> figs/fig_spice_models_qg

Models: the starting guess, the fitted VDMOS model (scripts/10_fit_vdmos.py)
and the onsemi vendor model if spice/models/2n7000_vendor.lib exists. Both are compared with the data
sheet set by VENDOR in _common.py - onsemi [onsemi_2n7000], the same die as
the onsemi vendor model.
"""
import numpy as np

import matplotlib.pyplot as plt

from _common import DIGITIZED, ROOT, VENDOR, save
from _spice import have, run_deck
from mosfetcv.extraction import load_digitized
from mosfetcv.plotting import IEEE_COL, INK_2, SERIES, fig, legend_below, log_axis_plain, use_style

DATASHEET = VENDOR     # data sheet the models are compared with

RSIG, RD, GAIN = 10e3, 1e3, 10.0
models = [m for m in ("guess", "onsemi", "fit") if have(m)]
caps = {}

# ---- 1. capacitances -------------------------------------------------------
for m in models:
    _, tag = run_deck("cap_sweep", m)
    d = np.loadtxt(ROOT / "data" / f"spice_caps{'_' + tag if tag else ''}.txt", skiprows=1)
    caps[m] = {"V": d[:, 1], "C_iss": d[:, 2], "C_oss": d[:, 3], "C_rss": d[:, 4]}

f, ax = fig(aspect=0.8)
styles = {"guess": dict(ls=":", lw=1), "onsemi": dict(ls="--", lw=1), "fit": dict(ls="-", lw=1.4)}
for key, c in zip(("C_iss", "C_oss", "C_rss"), SERIES):
    lab = key.replace("C_", "$C_{") + "}$"
    for m in models:
        ax.plot(caps[m]["V"], caps[m][key] * 1e12, color=c, label=f"{lab} {m} model", **styles[m])
    p = DIGITIZED / f"2n7000_{DATASHEET}_{key[2:]}.csv"
    if p.exists():
        vx, cy = load_digitized(p)
        ax.plot(vx, cy, "o", ms=2.5, mfc="none", color=c)
ax.set_yscale("log")
log_axis_plain(ax)
ax.set_xlabel(r"$V_{DS}$ (V)")
ax.set_ylabel("Capacitance (pF)")
legend_below(ax, ncol=2, note=f"Markers: {DATASHEET} datasheet; dotted: unfitted guess; dashed: vendor model; solid: fitted VDMOS")
save(f, "fig_spice_models_caps")

print(f"\nCapacitances at V_DS = 25 V [pF] (datasheet: {DATASHEET})")
for m in models:
    c = caps[m]
    print(f"  {m:7s} C_iss {np.interp(25, c['V'], c['C_iss'])*1e12:5.1f}  C_oss {np.interp(25, c['V'], c['C_oss'])*1e12:5.1f}"
          f"  C_rss {np.interp(25, c['V'], c['C_rss'])*1e12:5.2f}")
for k in ("iss", "oss", "rss"):
    p = DIGITIZED / f"2n7000_{DATASHEET}_{k}.csv"
    if p.exists():
        vx, cy = load_digitized(p)
        print(f"  datasheet C_{k} at 25 V: {np.interp(25, vx, cy):.2f}")


# ---- 2. common-source bandwidth ------------------------------------------
def bias_for_gain(m):
    """Gate bias giving |A_v| = GAIN at 1 kHz (saturation, so V_DD barely matters)."""
    lo, hi = 1.0, 6.0
    for _ in range(40):
        vg = 0.5 * (lo + hi)
        r, _ = run_deck("cs_amp", m, dict(VGQ=vg, RSIG=RSIG, RD=RD, VDD=40), tag=f"{m}_bias")
        a0 = 10 ** (r["a0"] / 20)
        # keep V_D high so the device stays saturated (gain falls again in triode)
        lo, hi = (vg, hi) if (a0 < GAIN and r["v(d)"] > 20) else (lo, vg)
        if abs(a0 / GAIN - 1) < 2e-3:
            break
    return vg, -r["i(vdd)"]


print(f"\nCommon-source stage, R_sig = {RSIG/1e3:g} kOhm, R_D = {RD/1e3:g} kOhm, |A_v| ~ {GAIN:g}")
print("  model    V_DS   A_v    f_-3dB SPICE   Miller estimate   C_in [pF]")
for m in models:
    vg, i_d = bias_for_gain(m)
    for vds in (2.0, 25.0):
        r, _ = run_deck("cs_amp", m, dict(VGQ=vg, RSIG=RSIG, RD=RD, VDD=vds + i_d * RD), tag=f"{m}_{vds:g}V")
        a0 = 10 ** (r["a0"] / 20)
        c = caps[m]
        cgd = np.interp(vds, c["V"], c["C_rss"])
        cgs = np.interp(vds, c["V"], c["C_iss"]) - cgd
        c_in = cgs + cgd * (1 + a0)
        f_m = 1 / (2 * np.pi * RSIG * c_in)
        print(f"  {m:7s} {r['v(d)']:5.1f}  {a0:5.1f}   {r['f3db']/1e3:7.0f} kHz      {f_m/1e3:7.0f} kHz      {c_in*1e12:6.1f}")
print("  (Miller estimate uses C at V_GS = 0 from cap_sweep; the stage is biased near V_T)")

# ---- 3. switching --------------------------------------------------------
print("\nResistive switching, V_DD = 15 V, R_L = 25 Ohm, R_GEN = 25 Ohm (datasheet: t_on, t_off <= 10 ns)")
for m in models:
    r, _ = run_deck("switching", m)
    print(f"  {m:7s} t_on {r['t_on']*1e9:5.1f} ns   t_off {r['t_off']*1e9:5.1f} ns")

# ---- 4. gate charge ------------------------------------------------------
use_style()
f, ax = plt.subplots(figsize=(IEEE_COL, 2.5))
p = DIGITIZED / f"2n7000_{DATASHEET}_qg_25V_500mA.csv"
if p.exists():
    q, v = load_digitized(p)
    keep = np.r_[True, np.diff(q) > 0]           # drop repeated segment end points
    q, v = q[keep], v[keep]
    ax.plot(q, v, "o", ms=2, mfc="none", color=INK_2, label=f"{DATASHEET} datasheet (Fig. 10)")
print("\nGate charge, V_DS = 25 V, I_D = 500 mA: Miller plateau and Q_G to reach V_GS = 9 V")
for m, c in zip(models, SERIES):
    _, tag = run_deck("gate_charge", m)
    d = np.loadtxt(ROOT / "data" / f"spice_gate_charge{'_' + tag if tag else ''}.txt", skiprows=1)
    qg, vg = d[:, 1] * 1e9, d[:, 2]
    ax.plot(qg, vg, color=c, **styles[m], label=f"{m} model")
    keep = np.r_[True, np.diff(qg) > 0]
    qg, vg = qg[keep], vg[keep]
    slope = np.gradient(vg, qg)
    win = (vg > 1) & (vg < 9)
    flat = win & (slope < 2 * slope[win].min())      # the Miller plateau: slowest V_GS rise
    q9 = np.interp(9.0, vg, qg) if vg.max() > 9 else np.nan
    print(f"  {m:9s} plateau {np.median(vg[flat]):.2f} V over {qg[flat].min():.2f}-{qg[flat].max():.2f} nC,"
          f" Q_G(9 V) {q9:.2f} nC")
if p.exists():
    flat = np.abs(np.gradient(v, q)) < 1e-6
    after = q > q[flat].max()
    print(f"  {'datasheet':9s} plateau {np.median(v[flat]):.2f} V over {q[flat].min():.2f}-{q[flat].max():.2f} nC,"
          f" Q_G(9 V) {np.interp(9.0, v[after], q[after]):.2f} nC")
ax.set_xlim(0, 2.5)
ax.set_ylim(0, 10)
ax.set_xlabel(r"Gate charge $Q_G$ (nC)")
ax.set_ylabel(r"$V_{GS}$ (V)")
ax.legend(loc="lower right")
f.tight_layout()
save(f, "fig_spice_models_qg")

for p in (ROOT / "data").glob("spice_cs_amp_*_*.txt"):
    p.unlink()
