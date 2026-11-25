"""Extract the 2N7000 curves from the onsemi data sheet 2N7000/D (NDS7002A-D,
Rev. 11) [onsemi_2n7000] directly from the PDF's vector paths, like
00_extract_microchip_datasheet.py.

  Fig. 9   Capacitance vs V_DS (f = 1 MHz, V_GS = 0), log-log, 1-50 V
  Fig. 10  Gate charge, V_GS vs Q_G at V_DS = 25 V, I_D = 115/280/500 mA

Fig. 9 starts at 1 V, so it says nothing about the low-V_DS region where the
1D C_gd fit separates area and doping. Fig. 10 is drawn as straight-line
segments (an idealized sketch); its I_D = 500 mA curve matches the
conditions of spice/gate_charge.cir (V_DD = 25 V, R_L = 50 Ohm).

Input : data/datasheets/onsemi_2n7000_NDS7002A-D.pdf (not committed: copyrighted)
Output: data/digitized/2n7000_onsemi_{iss,oss,rss}.csv          (V_DS [V], C [pF])
        data/digitized/2n7000_onsemi_qg_25V_{115,280,500}mA.csv (Q_G [nC], V_GS [V])
Needs : pip install pymupdf
"""
import sys

import numpy as np

from _common import DIGITIZED, ROOT

try:
    import pymupdf
except ImportError:
    sys.exit("pip install pymupdf")

PDF = ROOT / "data" / "datasheets" / "onsemi_2n7000_NDS7002A-D.pdf"
if not PDF.exists():
    sys.exit(f"missing {PDF.relative_to(ROOT)} - see data/README.md")

PAGE = 4  # 0-based: page 5
SOURCE = "onsemi 2N7000/D (NDS7002A-D) Rev. 11"
# Axis calibration from the plot gridlines (PDF points), read from the page:
# Fig 9 (log-log): x 97.3 -> 1 V, 217.6 -> 10 V;  y 663.5 -> 1 pF, 583.5 -> 10 pF
# Fig 10 (linear): x 342.2 -> 0 nC, 545.5 -> 2 nC; y 663.31 -> 0 V, 521.29 -> 10 V
FIG9 = dict(clip=(95, 515, 305, 665), x=(97.3, 217.6, 0, 1), y=(663.5, 583.5, 0, 1), log=True)
FIG10 = dict(clip=(340, 515, 550, 665), x=(342.2, 545.5, 0, 2), y=(663.31, 521.29, 0, 10), log=False)


def to_data(pts, fig):
    (px0, px1, x0, x1), (py0, py1, y0, y1) = fig["x"], fig["y"]
    pts = np.asarray(pts)
    xy = np.column_stack([x0 + (pts[:, 0] - px0) / (px1 - px0) * (x1 - x0),
                          y0 + (pts[:, 1] - py0) / (py1 - py0) * (y1 - y0)])
    return 10.0 ** xy if fig["log"] else xy


def sample_path(items, n=40):
    """Points along a path's line ('l') and cubic Bezier ('c') segments."""
    out = []
    for it in items:
        if it[0] == "l":
            a, b = np.array([it[1].x, it[1].y]), np.array([it[2].x, it[2].y])
            out += [tuple(a + t * (b - a)) for t in np.linspace(0, 1, n)]
        elif it[0] == "c":
            p0, p1, p2, p3 = (np.array([p.x, p.y]) for p in it[1:5])
            for t in np.linspace(0, 1, n):
                out.append(tuple((1 - t)**3 * p0 + 3 * (1 - t)**2 * t * p1 + 3 * (1 - t) * t**2 * p2 + t**3 * p3))
    return np.array(out)


def curve_paths(page, clip):
    """The data curves: black multi-segment paths drawn with the heavy pen."""
    r = pymupdf.Rect(*clip)
    return [d for d in page.get_drawings()
            if r.contains(d["rect"]) and len(d["items"]) > 1 and (d.get("width") or 0) > 0.9]


def clean(xy):
    xy = xy[np.argsort(xy[:, 0], kind="stable")]
    _, idx = np.unique(np.round(xy[:, 0], 4), return_index=True)
    return xy[idx]


def write(name, xy, header):
    path = DIGITIZED / name
    np.savetxt(path, xy, delimiter=",", fmt="%.4f",
               header=f"{header}\nExtracted from vector paths of {SOURCE} (scripts/00_extract_onsemi_datasheet.py)")
    print(f"wrote {path.relative_to(ROOT)} ({len(xy)} points, x {xy[0,0]:.2f}..{xy[-1,0]:.2f})")


def main():
    page = pymupdf.open(PDF)[PAGE]

    # --- Fig 9: three curves; label them by their value at 50 V ----------
    curves = [clean(to_data(sample_path(d["items"]), FIG9)) for d in curve_paths(page, FIG9["clip"])]
    assert len(curves) == 3, f"expected 3 capacitance curves, found {len(curves)}"
    curves.sort(key=lambda c: c[-1, 1])                    # C_rss < C_oss < C_iss at 50 V
    for name, c in zip(("rss", "oss", "iss"), curves):
        v = np.geomspace(c[0, 0], c[-1, 0], 60)                 # even spacing on the log axis
        c = np.column_stack([v, np.exp(np.interp(np.log(v), np.log(c[:, 0]), np.log(c[:, 1])))])
        write(f"2n7000_onsemi_{name}.csv", c, "V_DS [V], C [pF]; V_GS = 0, f = 1 MHz (Fig. 9)")

    # --- Fig 10: the 115 mA path runs on to 10 V; the 280/500 mA paths stop
    # at the end of their plateau and rejoin that common final line --------
    # Points stay in path order (Q_G never decreases along a curve).
    # sort by plateau height (start of the 2nd segment): lowest plateau = lowest I_D
    paths = sorted(curve_paths(page, FIG10["clip"]), key=lambda d: -d["items"][1][1].y)
    assert len(paths) == 3, f"expected 3 gate-charge curves, found {len(paths)}"
    full = max(paths, key=lambda d: d["rect"].width)
    top = full["items"][-1][2]                                          # end of the common final line
    for i_d, d in zip((115, 280, 500), paths):
        pts = sample_path(d["items"])
        if d is not full:
            end = d["items"][-1][2]                                     # plateau end, on the final line
            t = np.linspace(0, 1, 40)[:, None]
            a, b = np.array([end.x, end.y]), np.array([top.x, top.y])
            pts = np.vstack([pts, a + t * (b - a)])
        write(f"2n7000_onsemi_qg_25V_{i_d}mA.csv", to_data(pts, FIG10),
              f"Q_G [nC], V_GS [V]; V_DS = 25 V, I_D = {i_d} mA (Fig. 10)")


if __name__ == "__main__":
    main()
