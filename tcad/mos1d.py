"""Phase 5, step 1: 1D MOS capacitor in DEVSIM, cross-checked against
mosfetcv.poisson1d (same doping, oxide and constants -> same LF C-V).

Equilibrium (Poisson-only) simulation: both carrier types respond, so this
is the low-frequency curve. Run: python tcad/mos1d.py
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import devsim_setup as ds  # noqa: E402  (must come first: sets DEVSIM_MATH_LIBS)
import devsim  # noqa: E402
from devsim.python_packages import simple_physics as sp  # noqa: E402
from mosfetcv.constants import Vt, ni_si  # noqa: E402
from mosfetcv.poisson1d import mos_cv  # noqa: E402

N_A = 1e17          # cm^-3
T_OX = 10e-7        # cm (10 nm)
L_SI = 1.0e-4       # cm (1 um)
DEV, MESH = "moscap", "moscap_mesh"


def build():
    devsim.create_1d_mesh(mesh=MESH)
    devsim.add_1d_mesh_line(mesh=MESH, pos=-T_OX, ps=1e-7, tag="gate")
    devsim.add_1d_mesh_line(mesh=MESH, pos=0.0, ps=1e-8, ns=1e-8, tag="interface")
    devsim.add_1d_mesh_line(mesh=MESH, pos=L_SI, ps=2e-6, tag="body")
    devsim.add_1d_region(mesh=MESH, material="Oxide", region="oxide", tag1="gate", tag2="interface")
    devsim.add_1d_region(mesh=MESH, material="Si", region="silicon", tag1="interface", tag2="body")
    devsim.add_1d_contact(mesh=MESH, name="gate", tag="gate", material="metal")
    devsim.add_1d_contact(mesh=MESH, name="body", tag="body", material="metal")
    devsim.add_1d_interface(mesh=MESH, tag="interface", name="si_ox")
    devsim.finalize_mesh(mesh=MESH)
    devsim.create_device(mesh=MESH, device=DEV)

    ds.set_oxide(DEV, "oxide")
    ds.set_silicon(DEV, "silicon")
    devsim.node_model(device=DEV, region="silicon", name="NetDoping", equation=f"-{N_A}")
    ds.init_potential(DEV, "silicon")
    sp.CreateSiliconPotentialOnly(DEV, "silicon")
    sp.CreateSiliconPotentialOnlyContact(DEV, "silicon", "body")
    sp.CreateOxidePotentialOnly(DEV, "oxide", "log_damp")
    sp.CreateOxideContact(DEV, "oxide", "gate")
    sp.CreateSiliconOxideInterface(DEV, "si_ox")
    for c in ("gate", "body"):
        ds.set_bias(DEV, c, 0.0)
    ds.solve()


def sweep(v_targets):
    """Step the gate from 0 to each end of the range, reusing the last solution."""
    out = {}
    for branch in (np.sort(v_targets[v_targets <= 0])[::-1], np.sort(v_targets[v_targets > 0])):
        ds.set_bias(DEV, "gate", 0.0)
        ds.solve()
        for v in branch:
            ds.set_bias(DEV, "gate", float(v))
            ds.solve()
            out[float(v)] = ds.contact_charge(DEV, "gate")
    V = np.array(sorted(out))
    return V, np.array([out[v] for v in V])


def main():
    build()
    psi_b = Vt * np.arcsinh(-N_A * 1e6 / (2 * ni_si))     # gate metal at intrinsic level
    V = np.round(np.arange(-4.0, 5.0001, 0.025), 6)
    V, Qg = sweep(V)
    C_tcad = np.gradient(Qg, V)                            # F/cm^2 (LF)

    ref = mos_cv(N_A * 1e6, T_OX * 1e-2, V_FB=psi_b)
    C_ref = np.interp(V, ref["V_G"], ref["C_lf"]) * 1e-4   # F/m^2 -> F/cm^2
    inside = (V > ref["V_G"].min() + 0.1) & (V < ref["V_G"].max() - 0.1)
    err = np.abs(C_tcad[inside] / C_ref[inside] - 1)
    print(f"DEVSIM vs mosfetcv.poisson1d, LF C-V: max rel diff {err.max():.2%}, "
          f"median {np.median(err):.2%} over {inside.sum()} bias points")

    out = Path(__file__).resolve().parents[1] / "data" / "tcad_mos1d.csv"
    np.savetxt(out, np.column_stack([V, C_tcad, C_ref]), delimiter=",",
               header="V_G [V], C_LF DEVSIM [F/cm^2], C_LF poisson1d [F/cm^2]")
    print(f"wrote {out.relative_to(out.parents[1])}")
    return err.max()


if __name__ == "__main__":
    main()
