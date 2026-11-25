"""Fig: MOS C-V - depletion approximation vs 1D Poisson (LF and HF)."""
import numpy as np

from _common import save
from mosfetcv import analytical as an
from mosfetcv.constants import per_cm3, nm
from mosfetcv.plotting import INK_2, SERIES, fig
from mosfetcv.poisson1d import mos_cv

N_A = per_cm3(1e17)
T_OX = nm(10)

r = mos_cv(N_A, T_OX)
Cox = r["C_ox"]
V = np.linspace(r["V_G"].min(), r["V_G"].max(), 600)

f, ax = fig()
ax.plot(r["V_G"], r["C_lf"] / Cox, color=SERIES[0], label="Poisson, LF")
ax.plot(r["V_G"], r["C_hf"] / Cox, color=SERIES[1], label="Poisson, HF")
ax.plot(V, an.mos_cv_depletion(V, N_A, T_OX, mode="lf") / Cox, color=SERIES[0], ls="--", lw=1, label="Depletion approx., LF")
ax.plot(V, an.mos_cv_depletion(V, N_A, T_OX, mode="hf") / Cox, color=SERIES[1], ls="--", lw=1, label="Depletion approx., HF")
VT = an.threshold_voltage(N_A, T_OX)
ax.axvline(VT, color=INK_2, lw=0.6, ls=":")
ax.text(VT, 0.08, r" $V_T$", color=INK_2, fontsize=7)
ax.set_xlabel(r"Gate voltage $V_G$ (V)")
ax.set_ylabel(r"$C'/C'_{ox}$")
ax.set_ylim(0, 1.05)
ax.legend(loc="lower left")
ax.set_title(r"p-Si, $N_A=10^{17}$ cm$^{-3}$, $t_{ox}=10$ nm", loc="left")
save(f, "fig_mos_cv")
