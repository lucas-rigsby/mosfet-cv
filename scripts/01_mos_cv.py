"""Fig. 1: analytical MOS capacitor C'(V) and total C(V) = A C'(V).

Section II's equations evaluated for stated values: p-Si (the DMOS p-body,
where the channel forms), the Phase 4 gate oxide, and the gate area over the
p-body only. The gate-drift overlap sits over n-type drift and is the
separate gate-drain capacitor of Section IV, so it is not included in A. The depletion approximation [sze2007, taur2009] is drawn
with the 1D Poisson solution (Section III) for comparison, both low and
high frequency [nicollian1982].

  W(V)   = sqrt(2 eps_s psi_s(V) / (q N_A)),  psi_s from
           V - V_FB = psi_s + gamma sqrt(psi_s),  gamma = sqrt(2 q eps_s N_A)/C'_ox
  C'(V)  = (1/C'_ox + W/eps_s)^-1 = (eps_ox/t_ox) [1 + eps_ox W / (eps_s t_ox)]^-1
  C(V)   = A C'(V)
Inversion: for V > V_T, psi_s is held at 2 phi_F. HF: W stays at W_max
(C = C_min); LF: the inversion layer follows the signal (C -> C'_ox).
Accumulation (V < V_FB): C = C'_ox.
"""
import numpy as np

from _common import save
from mosfetcv import analytical as an
from mosfetcv.constants import Vt, ni_si, nm, per_cm3
from mosfetcv.plotting import INK_2, SERIES, fig
from mosfetcv.poisson1d import mos_cv

N_A = per_cm3(1e17)       # p-body doping of the 2D cell (tcad/dmos_cell.py)
T_OX = nm(65)             # Phase 4 / calibrated TCAD oxide
AREA = 0.033e-6           # m^2 = 0.033 mm^2: gate over the p-body, = C_gs (17.5 pF) / C'_ox
E_G = 1.12                # eV
# n+ poly gate, no oxide charge: phi_ms = -(E_g/2 + phi_F)
V_FB = -(E_G / 2 + Vt * np.log(N_A / ni_si))

Cox = an.cox(T_OX)
VT = an.threshold_voltage(N_A, T_OX, V_FB)
Cmin = 1 / (1 / Cox + an.max_depletion_width(N_A) / an.eps_si)
r = mos_cv(N_A, T_OX, V_FB=V_FB)
V = np.linspace(V_FB - 2, VT + 2, 800)

to_nF_cm2 = 1e9 * 1e-4    # F/m^2 -> nF/cm^2
f, ax = fig(aspect=0.75)
ax.plot(V, an.mos_cv_depletion(V, N_A, T_OX, V_FB, mode="lf") * to_nF_cm2, color=SERIES[0],
        label="Depletion approx., LF")
ax.plot(V, an.mos_cv_depletion(V, N_A, T_OX, V_FB, mode="hf") * to_nF_cm2, color=SERIES[1],
        label="Depletion approx., HF")
ax.plot(r["V_G"], r["C_hf"] * to_nF_cm2, color=SERIES[1], ls="--", lw=0.9, label="Poisson, HF")
ax.plot(r["V_G"], r["C_lf"] * to_nF_cm2, color=SERIES[0], ls="--", lw=0.9, label="Poisson, LF")
for v, lab in ((V_FB, r"$V_{FB}$"), (VT, r"$V_T$")):
    ax.axvline(v, color=INK_2, lw=0.6, ls=":")
    ax.text(v, 27, " " + lab, color=INK_2, fontsize=7)
ax.set_xlim(V[0], V[-1])
ax.set_ylim(0, Cox * to_nF_cm2 * 1.08)
ax.set_xlabel(r"Gate voltage $V$ (V)")
ax.set_ylabel(r"$C'$ (nF/cm$^2$)")
sec = ax.secondary_yaxis("right", functions=(lambda c: c / to_nF_cm2 * AREA * 1e12,
                                             lambda c: c / (AREA * 1e12) * to_nF_cm2))
sec.set_ylabel(r"$C = A\,C'$ (pF)")
ax.legend(loc="lower left", fontsize=6.5)
ax.set_title(rf"p-Si $N_A=10^{{17}}$ cm$^{{-3}}$, $t_{{ox}}$ = 65 nm, $A$ = 0.033 mm$^2$", loc="left", fontsize=7)
save(f, "fig_mos_cv")

print(f"C'_ox = {Cox*to_nF_cm2:.1f} nF/cm^2 -> A C'_ox = {Cox*AREA*1e12:.1f} pF")
print(f"V_FB = {V_FB:.2f} V, V_T = {VT:.2f} V, C_min = {Cmin*to_nF_cm2:.1f} nF/cm^2 -> {Cmin*AREA*1e12:.1f} pF "
      f"(W_max = {an.max_depletion_width(N_A)*1e9:.0f} nm)")
for v in (0.0, 1.0, 2.0):
    c = an.mos_cv_depletion(v, N_A, T_OX, V_FB, mode="hf")
    print(f"V = {v:.0f} V: C' = {c*to_nF_cm2:.1f} nF/cm^2, C = {c*AREA*1e12:.1f} pF")
