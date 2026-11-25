"""Phase 6: fit an ngspice VDMOS model [ngspice47] to the data sheet
(VENDOR in _common.py, onsemi [onsemi_2n7000]) -> spice/models/2n7000_vdmos_fit.lib

Each parameter comes from the physics fit or from one data-sheet curve:
  Cgs                C_gs from the Phase 4 decomposition (constant)
  Cjo, Vj, M         C_ds from the Phase 4 graded-junction fit (body diode)
  Cgdmin, Cgdmax, A  fitted to C_rss(V_DS) at V_GS = 0 (1-40 V) AND to the
                     gate charge at V_DS = 25 V, I_D = 500 mA (Fig. 10): the
                     charge at the end of the Miller plateau and at V_GS = 9 V.
                     C_rss only covers V_DG < 0; the plateau sweeps V_DG
                     through zero, where Cgdmax applies.
  Vto, Kp            fitted to the gate-charge plateaus of Fig. 10: a plateau
                     is the V_GS that carries I_D at V_DS = 25 V, so the
                     115/280/500 mA curves give three transfer-curve points
  Rg                 from the onsemi vendor model (the data sheet has none)
  Rd, Rs, Is, N, Rb  unchanged from the starting guess; bv = 60 V rating

Run: python scripts/10_fit_vdmos.py   (then 09_spice_models.py compares models)
"""
import re
import subprocess
import tempfile

import numpy as np
from scipy.optimize import least_squares

from _common import DIGITIZED, ROOT, VENDOR
from mosfetcv.extraction import fit_decomposed, load_digitized, resample

LIB = ROOT / "spice" / "models" / "2n7000_vdmos_fit.lib"
FIXED = dict(Lambda=0.01, Rd=0.8, Rs=0.4, Rg=2.18, Is=1e-14, N=1.0, Rb=0.2, bv=60)


def model_line(p):
    return ".model M2N7000_FIT VDMOS(" + " ".join(f"{k}={v:.6g}" for k, v in p.items()) + ")"


def ngspice(netlist):
    with tempfile.NamedTemporaryFile("w", suffix=".cir", delete=False) as f:
        f.write(netlist)
    out = subprocess.run(["ngspice", "-b", f.name], capture_output=True, text=True).stdout
    return [float(x) for x in re.findall(r"^\s*v\s*=\s*([-+0-9.eE]+)", out, flags=re.M)]


def crss(p, V):
    lines = [f"* C_rss sweep\n{model_line(p)}", "VG g 0 dc 0 ac 1", "VD d 0 dc 0", "M1 d g 0 M2N7000_FIT",
             ".control", "set noaskquit"]
    for v in V:
        lines += [f"alter VD dc = {v}", "ac lin 1 1meg 1meg", "let v = abs(imag(VD#branch))/(2*pi*1e6)", "print v"]
    return np.array(ngspice("\n".join(lines + [".endc", ".end"])))


def drain_current(p, vgs, vds=25.0):
    lines = [f"* transfer points\n{model_line(p)}", "VG g 0 dc 0", f"VD d 0 dc {vds}", "M1 d g 0 M2N7000_FIT",
             ".control", "set noaskquit"]
    for v in vgs:
        lines += [f"alter VG dc = {v}", "op", "let v = -i(VD)", "print v"]
    return np.array(ngspice("\n".join(lines + [".endc", ".end"])))


def gate_charge(p, v_end, vdd=25.0, rl=50.0):
    """Q_G [nC] when V_GS first reaches each value in v_end (1 mA gate current)."""
    lines = [f"* gate charge\n{model_line(p)}", f"VDD vdd 0 dc {vdd}", f"RL vdd d {rl}",
             "IG 0 g pwl(0 0 1n 1m)", "RLEAK g 0 100meg", "M1 d g 0 M2N7000_FIT",
             ".tran 2n 4u", ".control", "set noaskquit", "run"]
    for i, v in enumerate(v_end):
        lines += [f"meas tran t{i} when v(g)={v} rise=1", f"let v = t{i}*1e-3*1e9", "print v"]
    return np.array(ngspice("\n".join(lines + [".endc", ".end"])))


def plateau(path):
    q, v = load_digitized(path)
    keep = np.r_[True, np.diff(q) > 0]           # drop repeated segment end points
    q, v = q[keep], v[keep]
    flat = np.abs(np.gradient(v, q)) < 1e-6
    return float(np.median(v[flat]))


def main():
    # --- Phase 4 decomposition of the data sheet -------------------------
    C = {k: load_digitized(DIGITIZED / f"2n7000_{VENDOR}_{k}.csv", y_scale=1e-12) for k in ("iss", "oss", "rss")}
    lo = max(c[0].min() for c in C.values())
    V = np.unique(np.concatenate([np.linspace(lo, 2, 30), np.linspace(2, 40, 40)]))
    r = fit_decomposed(V, *(resample(*C[k], V) for k in ("iss", "oss", "rss")),
                       t_ox=65e-9, gd_vmax=1.0 if lo < 0.5 else lo + 1.0)
    p = dict(Vto=2.1, Kp=0.2, **FIXED, Cgs=r["C_gs_mean"], Cjo=r["C_j0"], Vj=r["V_j"], M=r["m"],
             Cgdmin=2e-12, Cgdmax=40e-12, A=0.5)

    # --- Vto, Kp against the gate-charge plateaus ------------------------
    pts = []
    for i_d in (115, 280, 500):
        f = DIGITIZED / f"2n7000_{VENDOR}_qg_25V_{i_d}mA.csv"
        if f.exists():
            pts.append((plateau(f), i_d * 1e-3))
    vgs, ids = np.array(pts).T

    def res_dc(x):
        return np.log(drain_current(dict(p, Vto=x[0], Kp=np.exp(x[1])), vgs) / ids)
    fd = least_squares(res_dc, [2.1, np.log(0.2)], diff_step=1e-3)
    p.update(Vto=fd.x[0], Kp=np.exp(fd.x[1]))

    # --- C_gd: Cgdmin, Cgdmax, A against C_rss AND the gate charge -------
    Vc = np.geomspace(max(lo, 1.0), 40, 25)
    target = np.exp(np.interp(np.log(Vc), np.log(C["rss"][0]), np.log(C["rss"][1])))
    q, v = load_digitized(DIGITIZED / f"2n7000_{VENDOR}_qg_25V_500mA.csv")
    keep = np.r_[True, np.diff(q) > 0]
    q, v = q[keep], v[keep]
    v_pl = plateau(DIGITIZED / f"2n7000_{VENDOR}_qg_25V_500mA.csv")
    after = q > q[np.abs(np.gradient(v, q)) < 1e-6].max()
    v_marks = np.array([v_pl + 0.5, 9.0])                 # just past the plateau, and near the top
    q_marks = np.interp(v_marks, v[after], q[after])       # nC
    W_QG = 1.0                                             # weight of each charge point vs one C_rss point

    def res_c(x):
        s = dict(p, Cgdmin=np.exp(x[0]), Cgdmax=np.exp(x[1]), A=np.exp(x[2]))
        return np.concatenate([np.log(crss(s, Vc) / target),
                               W_QG * np.log(gate_charge(s, v_marks) / q_marks)])
    fc = least_squares(res_c, np.log([p["Cgdmin"], p["Cgdmax"], p["A"]]), diff_step=1e-3)
    p.update(Cgdmin=np.exp(fc.x[0]), Cgdmax=np.exp(fc.x[1]), A=np.exp(fc.x[2]))
    rss_err = fc.fun[:len(Vc)]

    # --- report + write the library --------------------------------------
    print(f"=== VDMOS fit to the {VENDOR} 2N7000 data sheet ===")
    print(f"C_rss fit (1-40 V): rms log error {100*np.sqrt(np.mean(rss_err**2)):.1f} %")
    for v, t, m in zip(Vc[::6], target[::6], crss(p, Vc[::6])):
        print(f"   V_DS {v:5.1f} V   data {t*1e12:6.2f} pF   model {m*1e12:6.2f} pF")
    print(f"transfer (V_DS = 25 V): rms log error {100*np.sqrt(np.mean(fd.fun**2)):.1f} %")
    for v, i, m in zip(vgs, ids, drain_current(p, vgs)):
        print(f"   V_GS {v:.2f} V   data {i*1e3:5.0f} mA   model {m*1e3:5.0f} mA")
    print("gate charge (V_DS = 25 V, I_D = 500 mA):")
    for v, qd, qm in zip(v_marks, q_marks, gate_charge(p, v_marks)):
        print(f"   Q_G at V_GS = {v:.2f} V   data {qd:.2f} nC   model {qm:.2f} nC")
    for k in ("Vto", "Kp", "Cgs", "Cgdmin", "Cgdmax", "A", "Cjo", "Vj", "M"):
        print(f"   {k:7s} = {p[k]:.4g}")

    params = " ".join(f"{k}={v:.4g}" for k, v in p.items())
    params = re.sub(r"(.{1,70})(?:\s|$)", r"\1\n+ ", params).rstrip("+ \n")
    LIB.write_text(f"""* ---------------------------------------------------------------------------
* 2N7000 VDMOS model FITTED to the {VENDOR} data sheet [{VENDOR}_2n7000] for
* ngspice's VDMOS model [ngspice47]. Written by scripts/10_fit_vdmos.py - rerun
* it rather than editing this file.
*   Cgs           = C_gs from the Phase 4 decomposition (constant)
*   Cjo, Vj, M    = C_ds graded-junction fit (Phase 4), as the body diode
*   Cgdmin/max, A = fitted to C_rss at V_GS = 0, 1-40 V (rms {100*np.sqrt(np.mean(rss_err**2)):.1f} %)
*                   and to the Fig. 10 gate charge (V_DS = 25 V, I_D = 500 mA)
*   Vto, Kp       = fitted to the Fig. 10 gate-charge plateaus (V_DS = 25 V)
*   Rg            = onsemi vendor model; Rd, Rs, Lambda, Is, N, Rb = starting guess
* ---------------------------------------------------------------------------
.model M2N7000_FIT VDMOS({params})
""")
    print(f"wrote {LIB.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
