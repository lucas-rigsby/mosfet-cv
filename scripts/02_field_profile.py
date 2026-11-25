"""Fig: E(x) under the gate - Poisson vs depletion approximation."""
import numpy as np

from _common import save
from mosfetcv import analytical as an
from mosfetcv.constants import per_cm3
from mosfetcv.plotting import SERIES, fig
from mosfetcv.poisson1d import Poisson1D

N_A = per_cm3(1e17)
phi_F = an.fermi_potential(N_A)
s = Poisson1D(-N_A)

f, ax = fig()
cases = [(0.5 * phi_F, r"$\psi_s=\phi_F$/2"), (phi_F, r"$\psi_s=\phi_F$"), (2 * phi_F + 0.1, r"$\psi_s=2\phi_F$+0.1 V")]
for (psi, label), c in zip(cases, SERIES):
    sol = s.solve(s.psi_bulk + psi)
    E = -np.gradient(sol.psi, sol.x)
    x_nm = sol.x * 1e9
    ax.plot(x_nm, E / 1e5, color=c, label=label)          # V/m -> kV/cm
    ax.plot(x_nm, an.mos_field_profile(sol.x, psi, N_A) / 1e5, color=c, ls="--", lw=1)
ax.set_xlim(0, 1.6 * an.max_depletion_width(N_A) * 1e9)
ax.set_xlabel("Depth from Si/SiO$_2$ interface (nm)")
ax.set_ylabel("$E(x)$ (kV/cm)")
ax.legend(title="solid: Poisson, dashed: depletion approx.", title_fontsize=6.5)
save(f, "fig_field_profile")
