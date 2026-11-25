"""Phase 1 / 3 / 4 checks for the closed-form models and extraction."""
import numpy as np

from mosfetcv import analytical as an
from mosfetcv import extraction as ex
from mosfetcv.constants import eps_si, q


def test_field_profile_integrates_to_surface_potential():
    """Integral of E(x) over the depletion region equals psi_s (Poisson consistency)."""
    N, psi = 1e23, 0.6
    W = an.depletion_width(psi, N)
    x = np.linspace(0, 1.2 * W, 20001)
    E = an.mos_field_profile(x, psi, N)
    assert abs(np.trapezoid(E, x) / psi - 1) < 1e-3


def test_junction_charge_neutrality_and_field():
    N_A, N_D, V_R = 1e24, 1e22, 5.0
    W = an.junction_depletion_width(V_R, N_A, N_D)
    x = np.linspace(-W, W, 40001)
    E = an.junction_field_profile(x, V_R, N_A, N_D)
    Vbi = an.built_in_potential(N_A, N_D)
    assert abs(np.trapezoid(E, x) / (Vbi + V_R) - 1) < 1e-3


def test_junction_cap_one_sided_limit():
    """Heavily doped p+ side: C' -> sqrt(q eps N_D / 2(Vbi+V_R))."""
    N_A, N_D, V_R = 1e26, 1e22, 10.0
    Vbi = an.built_in_potential(N_A, N_D)
    expected = np.sqrt(q * eps_si * N_D / (2 * (Vbi + V_R)))
    assert abs(an.junction_capacitance(V_R, N_A, N_D) / expected - 1) < 1e-3


def test_profile_extraction_recovers_uniform_doping():
    N_D, area = 2e22, 1e-8
    V = np.linspace(0, 20, 200)
    C = an.junction_capacitance(V, 1e26, N_D, area)
    W, N = ex.doping_profile_from_cv(V, C, area)
    assert np.max(np.abs(N[2:-2] / N_D - 1)) < 1e-2
    assert np.all(np.diff(W) > 0)


def test_dmos_crss_falls_with_vds():
    caps = an.dmos_capacitances(np.array([0.0, 5.0, 25.0]))
    assert np.all(np.diff(caps["C_rss"]) < 0)
    assert np.all(caps["C_iss"] > caps["C_rss"])


def test_fit_recovers_known_parameters():
    """Synthetic datasheet from known params -> fit should recover them."""
    truth = an.DMOSParams(A_gs=2.5e-8, A_ov=3e-8, A_j=2e-7, N_D_drift=6e21)
    V = np.linspace(0.5, 40, 60)
    data = an.dmos_capacitances(V, truth)
    targets = {k: data[k] for k in ("C_iss", "C_oss", "C_rss")}
    fit, res = ex.fit_dmos(V, targets, p0=an.DMOSParams(), fixed_tox=truth.t_ox)
    for k in ("A_gs", "A_ov", "A_j", "N_D_drift"):
        assert abs(getattr(fit, k) / getattr(truth, k) - 1) < 1e-3, k


def test_breakdown_sanity():
    # ~1e16 cm^-3 drift supports roughly 50 V in a parallel-plane junction
    assert 40 < an.breakdown_voltage_parallel_plane(1e22) < 70
