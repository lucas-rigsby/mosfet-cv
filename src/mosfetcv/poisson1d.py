"""Phase 2: 1D nonlinear Poisson solver for the MOS capacitor.

Equation (Boltzmann statistics, equilibrium, Fermi level = 0):

    d^2 psi/dx^2 = (q/eps) (n - p - N_net),  n = ni e^{psi/Vt},  p = ni e^{-psi/Vt}

where psi is the potential relative to the intrinsic level and
N_net = N_D - N_A (negative for p-type). The surface potential psi(0) is
the sweep variable (Dirichlet), the deep bulk is charge neutral.

Numerics
--------
* x is scaled by the extrinsic Debye length, densities by |N_net(bulk)|,
  potentials by Vt, so every term is O(1).
* Geometric grid: fine at the interface (inversion/accumulation layers are
  ~1-5 nm), coarse in the bulk.
* Newton iteration with a tridiagonal Jacobian (scipy.linalg.solve_banded)
  and a damped update; continuation in psi_s from flat band outward.
* Small-signal capacitance from the *linearised* Poisson equation:
    - low frequency: both carriers follow the AC signal,
    - high frequency: minority carriers frozen (only majority responds).
  Surface flux uses a second-order half-cell correction.

Nonuniform doping: pass N_net as a callable of x [m]. That's what the
varactor (Phase 3) and drift-region (Phase 4/5) cases need.

Sources: the semiconductor equations and the exact uniform-doping Q_s(psi_s)
used for validation are from [sze2007]; the high-frequency assumption
(minority carriers cannot follow the AC signal, majority carriers can) and
LF/HF C-V interpretation follow [nicollian1982]; Newton iteration with
damping on a nonuniform grid is standard practice described in
[selberherr1984]. Linear algebra via SciPy [scipy2020], arrays via NumPy
[numpy2020].
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable

import numpy as np
from scipy.linalg import solve_banded

from .constants import Vt, eps_ox, eps_si, ni_si, q


def geometric_grid(L: float, h0: float, growth: float) -> np.ndarray:
    """Grid on [0, L] with first step h0 and ratio `growth` (last step trimmed)."""
    x = [0.0]
    h = h0
    while x[-1] + h < L:
        x.append(x[-1] + h)
        h *= growth
    if L - x[-1] < 0.3 * h / growth:  # avoid a sliver cell at the end
        x[-1] = L
    else:
        x.append(L)
    return np.asarray(x)


@dataclass
class PoissonSolution:
    psi: np.ndarray        # potential vs intrinsic level [V]
    x: np.ndarray          # grid [m]
    n: np.ndarray          # electron density [m^-3]
    p: np.ndarray          # hole density [m^-3]
    Q_s: float             # semiconductor charge per area [C/m^2]
    iterations: int


@dataclass
class Poisson1D:
    """1D semiconductor half-space for MOS-type problems.

    Parameters
    ----------
    N_net : float or callable(x [m]) -> m^-3
        Net doping N_D - N_A. Constant float for uniform doping.
    L : float, optional
        Domain depth [m]. Default: 8 W_max + 20 L_D.
    h0, growth : grid controls (first cell [m], geometric ratio).
    """

    N_net: float | Callable[[np.ndarray], np.ndarray]
    L: float | None = None
    h0: float = 2e-11
    growth: float = 1.03
    ni: float = ni_si
    eps: float = eps_si
    x: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        N_bulk_guess = abs(self.N_net(np.array([1e-3]))[0]) if callable(self.N_net) else abs(self.N_net)
        self.N_ref = N_bulk_guess
        self.L_D = np.sqrt(self.eps * Vt / (q * self.N_ref))
        if self.L is None:
            phi = Vt * np.log(self.N_ref / self.ni)
            W_max = np.sqrt(2 * self.eps * 2 * phi / (q * self.N_ref))
            self.L = 8 * W_max + 20 * self.L_D
        self.x = geometric_grid(self.L, self.h0, self.growth)
        Nn = self.N_net(self.x) if callable(self.N_net) else np.full_like(self.x, float(self.N_net))
        self.N = np.asarray(Nn, dtype=float)
        # scaled quantities
        self.xi = self.x / self.L_D
        self.h = np.diff(self.xi)
        self.Ns = self.N / self.N_ref
        self.nis = self.ni / self.N_ref
        # equilibrium bulk potential (charge neutrality at x = L)
        self.u_bulk = np.arcsinh(self.N[-1] / (2 * self.ni))
        self.majority = "p" if self.N[-1] < 0 else "n"

    # ---- helpers -------------------------------------------------------
    @property
    def psi_bulk(self) -> float:
        return self.u_bulk * Vt

    def _carriers(self, u):
        n = self.nis * np.exp(u)
        p = self.nis * np.exp(-u)
        return n, p

    def _laplacian_bands(self):
        h = self.h
        hm, hp = h[:-1], h[1:]                  # h_{i-1}, h_i for interior i
        a = 2.0 / (hm + hp)
        lower = a / hm                           # coefficient of u_{i-1}
        upper = a / hp                           # coefficient of u_{i+1}
        diag = -(lower + upper)
        return lower, diag, upper

    def _solve_tridiag(self, lower, diag, upper, rhs):
        m = diag.size
        ab = np.zeros((3, m))
        ab[0, 1:] = upper[:-1]
        ab[1, :] = diag
        ab[2, :-1] = lower[1:]
        return solve_banded((1, 1), ab, rhs)

    def _surface_flux(self, u, rho_s0):
        """du/dxi at xi=0 with half-cell correction; rho_s0 = scaled u''(0)."""
        return (u[1] - u[0]) / self.h[0] - 0.5 * self.h[0] * rho_s0

    # ---- DC solve --------------------------------------------------------
    def solve(self, psi_s: float, guess: np.ndarray | None = None,
              tol: float = 1e-10, max_iter: int = 200) -> PoissonSolution:
        """Solve for psi(x) with psi(0) = psi_s (relative to intrinsic) [V]."""
        us = psi_s / Vt
        if guess is None:
            u = self.u_bulk + (us - self.u_bulk) * np.exp(-self.xi)
        else:
            u = guess / Vt
        u = u.copy()
        u[0], u[-1] = us, self.u_bulk
        lower, diag0, upper = self._laplacian_bands()
        for it in range(1, max_iter + 1):
            n, p = self._carriers(u)
            ui = u[1:-1]
            lap = lower * u[:-2] + diag0 * ui + upper * u[2:]
            F = lap - (n[1:-1] - p[1:-1] - self.Ns[1:-1])
            diag = diag0 - (n[1:-1] + p[1:-1])
            du = self._solve_tridiag(lower, diag, upper, -F)
            # damping: cap the step at a few Vt (log-type limiter)
            du = np.sign(du) * np.log1p(np.abs(du))
            u[1:-1] += du
            if np.max(np.abs(du)) < tol:
                break
        else:
            raise RuntimeError(f"Newton did not converge at psi_s={psi_s:.4f} V")
        n, p = self._carriers(u)
        rho0 = n[0] - p[0] - self.Ns[0]          # scaled u''(0)
        dudxi = self._surface_flux(u, rho0)
        Q_s = self.eps * Vt / self.L_D * dudxi   # = eps dpsi/dx at x=0 (Gauss)
        return PoissonSolution(psi=u * Vt, x=self.x, n=n * self.N_ref,
                               p=p * self.N_ref, Q_s=Q_s, iterations=it)

    # ---- small-signal ----------------------------------------------------
    def surface_capacitance(self, sol: PoissonSolution, mode: str = "lf") -> float:
        """Semiconductor capacitance C'_s = -dQ_s/dpsi_s [F/m^2].

        mode = "lf": both carriers respond; "hf": minority frozen.
        """
        n = sol.n / self.N_ref
        p = sol.p / self.N_ref
        if mode == "lf":
            k = n + p
        elif mode == "hf":
            k = p if self.majority == "p" else n
        else:
            raise ValueError("mode must be 'lf' or 'hf'")
        lower, diag0, upper = self._laplacian_bands()
        diag = diag0 - k[1:-1]
        rhs = np.zeros(diag.size)
        rhs[0] = -lower[0] * 1.0                 # boundary du(0) = 1
        du = np.zeros_like(n)
        du[0] = 1.0
        du[1:-1] = self._solve_tridiag(lower, diag, upper, rhs)
        flux = self._surface_flux(du, k[0] * du[0])
        return -self.eps / self.L_D * flux


def mos_cv(N_A: float, t_ox: float, V_FB: float = 0.0, band_bending=None,
           N_net: float | Callable | None = None, **solver_kw) -> dict:
    """Full LF/HF C-V of a p-substrate MOS capacitor from the Poisson solver.

    band_bending : array of psi_s - psi_bulk values [V]; default spans
                   accumulation (-0.2 V) to strong inversion (2 phi_F + 0.2 V),
                   i.e. about +/-8 Vt past flat band / threshold. Going much
                   further pushes carrier densities past where Boltzmann
                   statistics (and this model) are valid.
    N_net        : override for nonuniform doping (callable of x); defaults to -N_A.

    Returns dict with V_G, C_lf, C_hf [F/m^2], band_bending, Q_s, C_ox.
    """
    solver = Poisson1D(N_net if N_net is not None else -abs(N_A), **solver_kw)
    phi_F = Vt * np.log(abs(N_A) / solver.ni)
    if band_bending is None:
        band_bending = np.linspace(-0.2, 2 * phi_F + 0.2, 241)
    band_bending = np.asarray(band_bending, dtype=float)
    Cox = eps_ox / t_ox

    # continuation outward from flat band
    order = np.argsort(np.abs(band_bending))
    Qs = np.empty_like(band_bending)
    Clf = np.empty_like(band_bending)
    Chf = np.empty_like(band_bending)
    sols: dict[int, PoissonSolution] = {}
    for idx in order:
        b = band_bending[idx]
        # nearest already-solved neighbour as initial guess
        done = [j for j in sols if np.sign(band_bending[j]) == np.sign(b) or band_bending[j] == 0]
        guess = sols[min(done, key=lambda j: abs(band_bending[j] - b))].psi if done else None
        if guess is not None:
            guess = guess.copy()
            guess[0] = solver.psi_bulk + b
        s = solver.solve(solver.psi_bulk + b, guess=guess)
        sols[idx] = s
        Qs[idx] = s.Q_s
        Cslf = solver.surface_capacitance(s, "lf")
        Cshf = solver.surface_capacitance(s, "hf")
        Clf[idx] = 1.0 / (1.0 / Cox + 1.0 / Cslf)
        Chf[idx] = 1.0 / (1.0 / Cox + 1.0 / Cshf)

    V_G = V_FB + band_bending - Qs / Cox
    return {"V_G": V_G, "C_lf": Clf, "C_hf": Chf, "band_bending": band_bending,
            "Q_s": Qs, "C_ox": Cox, "solver": solver}


def exact_surface_charge(band_bending, N_A: float, ni: float = ni_si, eps: float = eps_si):
    """Closed-form Q_s(psi) for a uniformly doped p-type substrate [sze2007].

    Q_s = -sign(psi) sqrt(2) eps Vt / L_D * F(psi), with
    F = sqrt[(e^{-b psi} + b psi - 1) + (n0/p0)(e^{b psi} - b psi - 1)], b = 1/Vt.
    Used as the reference solution in the tests.
    """
    psi = np.asarray(band_bending, dtype=float)
    u_b = np.arcsinh(-N_A / (2 * ni))
    p0 = ni * np.exp(-u_b)
    n0 = ni * np.exp(u_b)
    L_D = np.sqrt(eps * Vt / (q * p0))
    b = psi / Vt
    F = np.sqrt((np.exp(-b) + b - 1) + (n0 / p0) * (np.exp(b) - b - 1))
    return -np.sign(psi) * np.sqrt(2) * eps * Vt / L_D * F
