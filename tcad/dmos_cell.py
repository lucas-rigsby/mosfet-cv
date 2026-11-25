"""Phase 5, step 2: 2D planar vertical DMOS half-cell in DEVSIM [sanchez2022].

Structure: planar VDMOS cell as in [baliga2019] - n+ substrate (drain),
n- epi drift region, diffused p-body with p+ body tie, n+ source, gate
oxide, n+ poly gate over the channel and the JFET region. Half-cell from
the source/body center (x = 0) to the JFET center (x = HALF_PITCH);
symmetry means zero-flux side walls.

Physics: Poisson's equation with fixed quasi-Fermi levels (zero-current
approximation for the off state, V_GS = 0, reverse-biased body-drain
junction): electrons in the drift/substrate are at the drain potential,
holes and source electrons at the source potential. See
devsim_setup.create_silicon_potential_qf.

Capacitances are quasi-static: C_ij = dQ_i/dV_j from small bias steps
(holes supplied by the p-body DO follow the signal, as they do at the
1 MHz datasheet frequency):
    C_iss = dQ_g/dV_g             (drain, source fixed)
    C_rss = -dQ_d/dV_g = C_gd
    C_oss = dQ_d/dV_d             (gate, source fixed)
Results are per cm of cell width; scale by the device's total width
(fitted to the datasheet in scripts/08_tcad_figures.py).

N_EPI, HALF_PITCH (JFET width) and T_OX are calibrated to the onsemi data
sheet with tcad/calibrate.py, within the Phase 4 doping range; the other
geometry/doping values are PLAUSIBLE 60 V VALUES, NOT THE 2N7000's (the
manufacturer doesn't publish them).

Run (from repo root):  python tcad/dmos_cell.py      (~5-15 min)
Writes data/tcad_dmos_caps.csv and data/tcad_dmos_fields_<V>.npz.
Override geometry/doping for sweeps (see tcad/calibrate.py):
  python tcad/dmos_cell.py --n-epi 7e15 --half-pitch 5 --t-ox 0.065 \
      --vds 0,0.5,1,2,5,10,25 --out data/tcad_sweep/run.csv --no-snapshots
"""
import argparse
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import devsim_setup as ds  # noqa: E402  (must come first: sets DEVSIM_MATH_LIBS)
import devsim  # noqa: E402
from devsim.python_packages import simple_physics as sp  # noqa: E402

from mosfetcv.constants import Vt, ni_si  # noqa: E402

UM = 1e-4  # cm per um

# ---------------- geometry [um] ----------------
HALF_PITCH = 7.0       # x extent of the half-cell (calibrated, tcad/calibrate.py)
T_OX = 0.065           # gate oxide (Phase 4: 60-70 nm for the 60 V rating)
SRC_CONTACT = 1.0      # source/body contact: x in [0, SRC_CONTACT]
GATE_START = 1.6       # gate: x in [GATE_START, HALF_PITCH]
EPI = 5.0              # n- drift thickness
T_SUB = 1.0            # n+ substrate shown below the epi

# ---------------- doping [cm^-3, um] ----------------
N_EPI = 8.6e15         # calibrated within the Phase 4 range (6.3-8.6e15)
N_SUB = 1e19
N_BODY = 1e17          # p-body peak (surface)
BODY_EDGE = 3.0        # lateral mask edge of the p-body
BODY_LAT = 0.5         # lateral diffusion length
BODY_DEPTH = 0.87      # Gaussian depth -> junction ~1.5 um
N_BODYTIE = 1e19       # p+ body tie under the contact
TIE_EDGE = 0.6
N_SRC = 1e20           # n+ source between TIE_EDGE and SRC_EDGE
SRC_EDGE = 2.0
SRC_DEPTH = 0.15

# n+ poly gate: its intrinsic level sits Vt*ln(N_poly/n_i) below its Fermi
# level, so V_GS = 0 means gate Potential = +GATE_OFFSET (DEVSIM's oxide
# contact sets Potential = bias directly, i.e. a midgap metal).
GATE_OFFSET = Vt * np.log(1e26 / ni_si)   # 1e20 cm^-3 poly

DEV, MESH = "dmos", "dmos_mesh"
CONTACTS_SI = ("source", "drain")
VDS_POINTS = [0, 0.25, 0.5, 1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20, 25, 30, 35, 40]
FIELD_SNAPSHOTS = (0.0, 5.0, 25.0)
DV = 0.02   # small-signal step [V]


def net_doping_expr():
    # note: in DEVSIM/symdiff unary minus binds tighter than ^, so write
    # exp(-((y/s)^2)), never exp(-(y/s)^2) (that squares the minus sign).
    u = UM
    erfc_lat = lambda edge, L: f"0.5*erfc((x-{edge*u})/{L*u})"          # noqa: E731
    window = (f"0.5*erfc((x-{SRC_EDGE*u})/{0.1*u})*0.5*erfc(-(x-{TIE_EDGE*u})/{0.1*u})")
    terms = [
        f"{N_EPI}",
        f"{N_SUB}*0.5*(1+erf((y-{EPI*u})/{0.2*u}))",
        f"{N_SRC}*exp(-((y/{SRC_DEPTH*u})^2))*{window}",
        f"-{N_BODY}*exp(-((y/{BODY_DEPTH*u})^2))*{erfc_lat(BODY_EDGE, BODY_LAT)}",
        f"-{N_BODYTIE}*exp(-((y/{0.2*u})^2))*{erfc_lat(TIE_EDGE, 0.1)}",
    ]
    return " + ".join(terms)


def build_mesh():
    u = UM
    devsim.create_2d_mesh(mesh=MESH)
    # Keep cell aspect ratios <= ~5: DEVSIM's tensor mesher splits rectangles
    # into right triangles, and very flat ones (we tried 0.2 um x 2 nm) make
    # drift-diffusion Newton iterations cycle without converging.
    xlines = [(0.0, 0.05), (TIE_EDGE, 0.03), (SRC_CONTACT - 0.1, 0.02), (SRC_CONTACT, 0.02),
              (GATE_START, 0.03), (SRC_EDGE, 0.03), (BODY_EDGE, 0.05), (BODY_EDGE + 0.6, 0.05),
              (HALF_PITCH, 0.05)]
    for pos, sp_ in xlines:
        devsim.add_2d_mesh_line(mesh=MESH, dir="x", pos=pos * u, ps=sp_ * u, ns=sp_ * u)
    ylines = [(-T_OX - 0.05, 0.05, 0.05), (-T_OX, 0.01, 0.01), (0.0, 0.01, 0.01),
              (0.2, 0.02, 0.02), (1.5, 0.05, 0.05), (EPI, 0.1, 0.1), (EPI + T_SUB, 0.25, 0.25),
              (EPI + T_SUB + 0.25, 0.25, 0.25)]
    for pos, ns, ps in ylines:
        devsim.add_2d_mesh_line(mesh=MESH, dir="y", pos=pos * u, ns=ns * u, ps=ps * u)
    b = 1e-10
    # DEVSIM's 2D mesher only creates a contact on an edge shared with another
    # region, so outside boundaries that carry contacts are faced with "gas".
    devsim.add_2d_region(mesh=MESH, material="gas", region="gas_top",
                         xl=0, xh=HALF_PITCH * u, yl=(-T_OX - 0.05) * u, yh=-T_OX * u)
    devsim.add_2d_region(mesh=MESH, material="gas", region="gas_src",
                         xl=0, xh=SRC_CONTACT * u, yl=-T_OX * u, yh=0)
    devsim.add_2d_region(mesh=MESH, material="gas", region="gas_bot",
                         xl=0, xh=HALF_PITCH * u, yl=(EPI + T_SUB) * u, yh=(EPI + T_SUB + 0.25) * u)
    devsim.add_2d_region(mesh=MESH, material="Si", region="silicon",
                         xl=0, xh=HALF_PITCH * u, yl=0, yh=(EPI + T_SUB) * u)
    devsim.add_2d_region(mesh=MESH, material="Ox", region="oxide",
                         xl=SRC_CONTACT * u, xh=HALF_PITCH * u, yl=-T_OX * u, yh=0)
    # stop the source contact short of the oxide edge: a node that is both a
    # contact node and a Si/SiO2 interface node makes drift-diffusion cycle
    devsim.add_2d_contact(mesh=MESH, name="source", material="metal", region="silicon",
                          xl=0, xh=(SRC_CONTACT - 0.1) * u, yl=0, yh=0, bloat=b)
    devsim.add_2d_contact(mesh=MESH, name="drain", material="metal", region="silicon",
                          xl=0, xh=HALF_PITCH * u, yl=(EPI + T_SUB) * u, yh=(EPI + T_SUB) * u, bloat=b)
    devsim.add_2d_contact(mesh=MESH, name="gate", material="metal", region="oxide",
                          xl=GATE_START * u, xh=HALF_PITCH * u, yl=-T_OX * u, yh=-T_OX * u, bloat=b)
    devsim.add_2d_interface(mesh=MESH, name="si_ox", region0="silicon", region1="oxide",
                            xl=SRC_CONTACT * u, xh=HALF_PITCH * u, yl=0, yh=0, bloat=b)
    devsim.finalize_mesh(mesh=MESH)
    devsim.create_device(mesh=MESH, device=DEV)


def setup_physics():
    """Zero-current quasi-Fermi model (see devsim_setup.create_silicon_potential_qf).

    PhiN = drain_bias everywhere except the n+ source neighborhood (PhiN = 0),
    PhiP = 0 (holes belong to the grounded body/source). The switch-over sits
    inside the p-body, where electrons are negligible either way.
    """
    u = UM
    ds.set_oxide(DEV, "oxide")
    ds.set_silicon(DEV, "silicon")
    devsim.node_model(device=DEV, region="silicon", name="NetDoping", equation=net_doping_expr())
    for c in CONTACTS_SI:
        ds.set_bias(DEV, c, 0.0)
    ds.set_bias(DEV, "gate", GATE_OFFSET)
    src_zone = (f"0.5*erfc((x-{(SRC_EDGE + 0.3)*u})/{0.1*u})"
                f"*0.5*erfc((y-{0.6*u})/{0.05*u})")
    devsim.node_model(device=DEV, region="silicon", name="DrainSide", equation=f"1-{src_zone}")
    ds.init_potential(DEV, "silicon")
    ds.create_silicon_potential_qf(DEV, "silicon", phi_n="drain_bias*DrainSide", phi_p="0")
    for c in CONTACTS_SI:
        sp.CreateSiliconPotentialOnlyContact(DEV, "silicon", c)
    sp.CreateOxidePotentialOnly(DEV, "oxide", "log_damp")
    sp.CreateOxideContact(DEV, "oxide", "gate")
    sp.CreateSiliconOxideInterface(DEV, "si_ox")
    ds.solve(max_iter=100)


def charges():
    """Terminal charges [C per cm of width].

    Gate: Gauss's-law flux through the gate contact. Drain and source: in the
    zero-current model the semiconductor charge is assigned to the terminal
    that supplies its mobile carriers - electrons in the drift/substrate come
    from the drain, holes and n+ source electrons from the source (fixed
    dopant charge doesn't move, so it drops out of every dQ). The three
    must sum to a constant; small_signal() checks that.
    """
    get = lambda n: np.array(devsim.get_node_model_values(device=DEV, region="silicon", name=n))  # noqa: E731
    vol, n, p, side = get("NodeVolume"), get("IntrinsicElectrons"), get("IntrinsicHoles"), get("DrainSide")
    q = devsim.get_parameter(device=DEV, region="silicon", name="ElectronCharge")
    return {
        "gate": ds.contact_charge(DEV, "gate"),
        "drain": -q * np.sum(n * side * vol),
        "source": q * np.sum(p * vol) - q * np.sum(n * (1 - side) * vol),
    }


def ramp_drain(v_from, v_to, max_step=1.0):
    n = max(1, int(np.ceil(abs(v_to - v_from) / max_step)))
    for v in np.linspace(v_from, v_to, n + 1)[1:]:
        ds.set_bias(DEV, "drain", float(v))
        ds.solve(max_iter=100)


def small_signal(vds):
    """Quasi-static C_iss, C_rss, C_oss at the present bias [F/cm]."""
    q0 = charges()
    ds.set_bias(DEV, "gate", GATE_OFFSET + DV)
    ds.solve()
    qg = charges()
    ds.set_bias(DEV, "gate", GATE_OFFSET)
    ds.set_bias(DEV, "drain", vds + DV)
    ds.solve()
    qd = charges()
    ds.set_bias(DEV, "drain", vds)
    ds.solve()
    C_iss = (qg["gate"] - q0["gate"]) / DV
    C_rss = -(qg["drain"] - q0["drain"]) / DV
    C_oss = (qd["drain"] - q0["drain"]) / DV
    # charge conservation: a gate step must be balanced by drain + source
    imbalance = sum(qg[k] - q0[k] for k in qg) / (qg["gate"] - q0["gate"])
    return C_iss, C_oss, C_rss, imbalance


def snapshot(vds, outdir):
    get = lambda n: np.array(devsim.get_node_model_values(device=DEV, region="silicon", name=n))  # noqa: E731
    np.savez_compressed(outdir / f"tcad_dmos_fields_{vds:g}V.npz",
                        x=get("x"), y=get("y"), N=get("NetDoping"), n=get("IntrinsicElectrons"),
                        p=get("IntrinsicHoles"), psi=get("Potential"),
                        geom=np.array([HALF_PITCH, GATE_START, SRC_CONTACT, EPI + T_SUB]))


def parse_args():
    a = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    a.add_argument("--n-epi", type=float, help=f"drift doping [cm^-3] (default {N_EPI:g})")
    a.add_argument("--half-pitch", type=float, help=f"half-cell width [um] (default {HALF_PITCH:g}); "
                   f"JFET half-width = half-pitch - BODY_EDGE ({BODY_EDGE:g} um)")
    a.add_argument("--t-ox", type=float, help=f"gate oxide [um] (default {T_OX:g})")
    a.add_argument("--vds", help="comma-separated V_DS points [V]")
    a.add_argument("--out", help="output CSV (default data/tcad_dmos_caps.csv)")
    a.add_argument("--no-snapshots", action="store_true", help="skip the field snapshots")
    return a.parse_args()


def main():
    global N_EPI, HALF_PITCH, T_OX, VDS_POINTS
    args = parse_args()
    N_EPI = args.n_epi or N_EPI
    HALF_PITCH = args.half_pitch or HALF_PITCH
    T_OX = args.t_ox or T_OX
    if HALF_PITCH < BODY_EDGE + 0.8:
        sys.exit(f"--half-pitch must be >= {BODY_EDGE + 0.8:g} um (body edge + mesh margin)")
    if args.vds:
        VDS_POINTS = [float(v) for v in args.vds.split(",")]
    t0 = time.time()
    outdir = Path(__file__).resolve().parents[1] / "data"
    out = Path(args.out).resolve() if args.out else outdir / "tcad_dmos_caps.csv"
    print(f"N_EPI = {N_EPI:.3g} cm^-3, HALF_PITCH = {HALF_PITCH:g} um, T_OX = {T_OX*1e3:g} nm", flush=True)
    build_mesh()
    setup_physics()
    rows, v_prev = [], 0.0
    for v in VDS_POINTS:
        ramp_drain(v_prev, v, max_step=0.5 if v <= 5 else 2.0)
        v_prev = v
        C_iss, C_oss, C_rss, imb = small_signal(v)
        rows.append((v, C_iss, C_oss, C_rss))
        print(f"V_DS={v:5.2f} V  C_iss={C_iss*1e12:8.3f}  C_oss={C_oss*1e12:8.3f}  "
              f"C_rss={C_rss*1e12:8.3f}  pF/cm   charge balance {imb:+.1e}   "
              f"({time.time()-t0:5.1f} s)", flush=True)
        if not args.no_snapshots and any(abs(v - s) < 1e-9 for s in FIELD_SNAPSHOTS):
            snapshot(v, outdir)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savetxt(out, np.array(rows), delimiter=",",
               header=f"V_DS [V], C_iss, C_oss, C_rss [F per cm of half-cell width]\n"
                      f"N_EPI = {N_EPI:.4g} cm^-3, HALF_PITCH = {HALF_PITCH:g} um, T_OX = {T_OX:g} um")
    print(f"wrote {out} ({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    main()
