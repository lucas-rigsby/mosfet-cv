"""Phase 5 calibration: sweep drift doping and JFET width of the 2D cell
(tcad/dmos_cell.py) against the data-sheet C_iss/C_oss/C_rss [onsemi_2n7000].

For each (N_EPI, HALF_PITCH) the cell is simulated at V_GS = 0 over 1-40 V,
one width factor is fitted (least squares in log, as scripts/08 does), and
the rms log error over all three curves is reported. Because the width is
fitted, the match is on the SHAPE of the curves and on the ratios between
them. T_OX is fixed at the Phase 4 value; the JFET half-width is
HALF_PITCH - BODY_EDGE (3 um).

Run (from repo root):  python tcad/calibrate.py        (~2-4 min, 4 processes)
Writes data/tcad_calibration.csv; per-run curves in data/tcad_sweep/.
"""
import itertools
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
from _common import DIGITIZED, VENDOR  # noqa: E402
from mosfetcv.extraction import load_digitized  # noqa: E402

T_OX = 0.065                                          # um, Phase 4 (60-70 nm for the 60 V rating)
N_EPI = (5e15, 6.3e15, 7.3e15, 8.6e15, 1e16)          # cm^-3; Phase 4 range 6.3-8.6e15
HALF_PITCH = (3.8, 4.25, 4.5, 5.0, 6.0, 7.0, 8.0)     # um -> JFET half-width 0.8-5 um
VDS = "0,0.5,1,1.5,2,3,4,5,6,8,10,12,15,20,25,30,35,40"
V_FIT = np.geomspace(1.05, 40, 40)                    # compare where the data exist
OUT = ROOT / "data" / "tcad_sweep"


def run(n_epi, hp):
    out = OUT / f"n{n_epi:.2e}_hp{hp:g}.csv"
    if not out.exists():
        cmd = [sys.executable, str(ROOT / "tcad" / "dmos_cell.py"), "--n-epi", f"{n_epi:g}",
               "--half-pitch", f"{hp:g}", "--t-ox", f"{T_OX:g}", "--vds", VDS,
               "--out", str(out), "--no-snapshots"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode or not out.exists():
            return n_epi, hp, None
    return n_epi, hp, np.loadtxt(out, delimiter=",")


def logi(x, y, v):
    return np.interp(np.log(v), np.log(x), np.log(y))


def score(d, data):
    """rms log error with one fitted width factor, plus shape ratios."""
    V = d[:, 0]
    tc = {"iss": d[:, 1], "oss": d[:, 2], "rss": d[:, 3]}
    res = {k: logi(data[k][0], data[k][1], V_FIT) - logi(V[V > 0], tc[k][V > 0], V_FIT) for k in tc}
    log_w = np.mean(np.concatenate(list(res.values())))
    rms = np.sqrt(np.mean(np.concatenate([r - log_w for r in res.values()]) ** 2))
    ratio = {k: np.interp(1, V, tc[k]) / np.interp(25, V, tc[k]) for k in tc}
    return np.exp(log_w), rms, ratio


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    data = {k: load_digitized(DIGITIZED / f"2n7000_{VENDOR}_{k}.csv", y_scale=1e-12) for k in ("iss", "oss", "rss")}
    target = {k: np.exp(logi(*data[k], 1.05) - logi(*data[k], 25)) for k in data}
    print(f"{VENDOR} data: C(1V)/C(25V) iss {target['iss']:.2f}  oss {target['oss']:.2f}  rss {target['rss']:.2f}")
    grid = list(itertools.product(N_EPI, HALF_PITCH))
    with ThreadPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lambda a: run(*a), grid))
    rows = []
    print("  N_EPI      half-pitch  JFET   width   rms log err   C(1V)/C(25V): iss   oss   rss")
    for n_epi, hp, d in results:
        if d is None:
            print(f"  {n_epi:.2e}  {hp:4.2f} um   FAILED")
            continue
        w, rms, ratio = score(d, data)
        rows.append((n_epi, hp, hp - 3.0, w, rms, ratio["iss"], ratio["oss"], ratio["rss"]))
        print(f"  {n_epi:.2e}  {hp:4.2f} um  {hp-3:4.2f}  {w:6.2f}   {100*rms:6.1f} %"
              f"           {ratio['iss']:4.2f}  {ratio['oss']:4.2f}  {ratio['rss']:4.2f}")
    rows = np.array(rows)
    np.savetxt(ROOT / "data" / "tcad_calibration.csv", rows, delimiter=",", fmt="%.4g",
               header=f"N_EPI [cm^-3], HALF_PITCH [um], JFET half-width [um], width factor [cm], "
                      f"rms log error, C(1V)/C(25V) iss, oss, rss; T_OX = {T_OX} um; data: {VENDOR}")
    best = rows[np.argmin(rows[:, 4])]
    print(f"\nbest: N_EPI = {best[0]:.3g} cm^-3, HALF_PITCH = {best[1]:g} um (JFET half-width {best[2]:g} um),"
          f" rms {100*best[4]:.1f} %, width {best[3]:.2f} cm")


if __name__ == "__main__":
    main()
