"""Phase 2 validation: the numerical solver against exact / limiting results."""
import numpy as np
import pytest

from mosfetcv import analytical as an
from mosfetcv.poisson1d import Poisson1D, exact_surface_charge, mos_cv

N_A = 1e23      # 1e17 cm^-3
T_OX = 10e-9


@pytest.fixture(scope="module")
def cv():
    return mos_cv(N_A, T_OX)


def test_surface_charge_matches_exact(cv):
    """Uniform doping has a closed-form Q_s(psi_s) (Sze & Ng)."""
    Qex = exact_surface_charge(cv["band_bending"], N_A)
    mask = np.abs(cv["band_bending"]) > 1e-3
    rel = np.abs(cv["Q_s"][mask] / Qex[mask] - 1)
    assert rel.max() < 2e-3


def test_lf_small_signal_matches_dQ_dpsi(cv):
    """Linearised LF capacitance must equal -dQ_s/dpsi_s from the DC sweep."""
    Cs = -np.gradient(cv["Q_s"], cv["band_bending"])
    C = 1 / (1 / cv["C_ox"] + 1 / Cs)
    rel = np.abs(C[3:-3] / cv["C_lf"][3:-3] - 1)
    assert rel.max() < 1e-2


def test_limits(cv):
    Cox = cv["C_ox"]
    # strong accumulation and LF strong inversion -> C_ox
    assert cv["C_lf"][0] / Cox > 0.95
    assert cv["C_lf"][-1] / Cox > 0.95
    # HF strong inversion -> C_min of the depletion approximation (within 10 %)
    Cmin = an.mos_cv_depletion(10.0, N_A, T_OX, mode="hf")
    assert abs(cv["C_hf"][-1] / Cmin - 1) < 0.10


def test_mid_depletion_agrees_with_depletion_approximation(cv):
    """Away from the corners the depletion approximation should be close."""
    VT = an.threshold_voltage(N_A, T_OX)
    sel = (cv["V_G"] > 0.3 * VT) & (cv["V_G"] < 0.8 * VT)
    C_dep = an.mos_cv_depletion(cv["V_G"][sel], N_A, T_OX, mode="hf")
    assert np.max(np.abs(cv["C_hf"][sel] / C_dep - 1)) < 0.05


def test_flatband_capacitance():
    """At flat band C'_s = eps/L_D (textbook result)."""
    s = Poisson1D(-N_A)
    sol = s.solve(s.psi_bulk)
    Cs = s.surface_capacitance(sol, "lf")
    assert abs(Cs / (an.eps_si / an.debye_length(N_A)) - 1) < 1e-2


def test_grid_convergence():
    """Refining the grid should not move Q_s at threshold by more than 0.1 %."""
    psi = 2 * an.fermi_potential(N_A)
    coarse = Poisson1D(-N_A, h0=4e-11, growth=1.05)
    fine = Poisson1D(-N_A, h0=5e-12, growth=1.015)
    q1 = coarse.solve(coarse.psi_bulk + psi).Q_s
    q2 = fine.solve(fine.psi_bulk + psi).Q_s
    assert abs(q1 / q2 - 1) < 1e-3
