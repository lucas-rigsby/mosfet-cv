"""Extract the 2N7000 curves from the Microchip data sheet DS20005695A
[microchip_2n7000] directly from the PDF's vector paths.

The plots in this data sheet are vector graphics, so instead of clicking
points in WebPlotDigitizer we read the curve paths themselves and map them
to data units with the plot gridlines. Accuracy is limited by how the
vendor drew the curves (they are smoothed "typical" curves), not by us.

  Fig. 2-9  Capacitance vs V_DS (f = 1 MHz, V_GS = 0): C_iss, C_oss, C_rss
  Fig. 2-12 Gate charge, V_GS vs Q_G at V_DS = 10 V and 40 V

Input : data/datasheets/microchip_2n7000_DS20005695A.pdf (not committed:
        copyrighted; download it from microchip.com)
Output: data/digitized/2n7000_microchip_{iss,oss,rss}.csv  (V_DS [V], C [pF])
        data/digitized/2n7000_microchip_qg_{10,40}V.csv     (Q_G [nC], V_GS [V])
Needs : pip install pymupdf
"""
import sys

import numpy as np

from _common import DIGITIZED, ROOT

try:
    import pymupdf
except ImportError:
    sys.exit("pip install pymupdf")

PDF = ROOT / "data" / "datasheets" / "microchip_2n7000_DS20005695A.pdf"
if not PDF.exists():
    sys.exit(f"missing {PDF.relative_to(ROOT)} - see data/README.md")

PAGE = 4  # 0-based: "DS20005695A-page 5"
# Axis calibration from the plot gridlines (PDF points), read from the page:
# Fig 2-9:  x = 133.30 -> 0 V, 262.33 -> 40 V;  y = 606.29 -> 0 pF, 471.87 -> 100 pF
# Fig 2-12: x = 383.80 -> 0 nC, 516.57 -> 1 nC;  y = 601.58 -> 0 V, 468.79 -> 10 V
FIG29 = dict(clip=(80, 460, 300, 635), x=(133.30, 262.33, 0, 40), y=(606.29, 471.87, 0, 100))
FIG212 = dict(clip=(333, 460, 550, 630), x=(383.80, 516.57, 0, 1.0), y=(601.58, 468.79, 0, 10))


def to_data(pts, fig):
    (px0, px1, x0, x1), (py0, py1, y0, y1) = fig["x"], fig["y"]
    pts = np.asarray(pts)
    return np.column_stack([x0 + (pts[:, 0] - px0) / (px1 - px0) * (x1 - x0),
                            y0 + (pts[:, 1] - py0) / (py1 - py0) * (y1 - y0)])


def sample_path(items, n=40):
    """Points along a path's line ('l') and cubic Bezier ('c') segments."""
    out = []
    for it in items:
        if it[0] == "l":   # straight segment: sample it too, so fits see it
            a, b = np.array([it[1].x, it[1].y]), np.array([it[2].x, it[2].y])
            out += [tuple(a + t * (b - a)) for t in np.linspace(0, 1, n)]
        elif it[0] == "c":
            p0, p1, p2, p3 = (np.array([p.x, p.y]) for p in it[1:5])
            for t in np.linspace(0, 1, n):
                out.append(tuple((1 - t)**3 * p0 + 3 * (1 - t)**2 * t * p1 + 3 * (1 - t) * t**2 * p2 + t**3 * p3))
    return np.array(out)


def red_paths(page, clip):
    r = pymupdf.Rect(*clip)
    return [d for d in page.get_drawings()
            if r.contains(d["rect"]) and d.get("color") and d["color"][0] > 0.4 and d["color"][1] < 0.3]


def clean(xy):
    xy = xy[np.argsort(xy[:, 0])]
    _, idx = np.unique(np.round(xy[:, 0], 4), return_index=True)
    return xy[idx]


def write(name, xy, header):
    path = DIGITIZED / name
    np.savetxt(path, xy, delimiter=",", fmt="%.4f",
               header=f"{header}\nExtracted from vector paths of Microchip DS20005695A (scripts/00_extract_microchip_datasheet.py)")
    print(f"wrote {path.relative_to(ROOT)} ({len(xy)} points, x {xy[0,0]:.2f}..{xy[-1,0]:.2f})")


def main():
    page = pymupdf.open(PDF)[PAGE]

    # --- Fig 2-9: three curves; label them by their value at 40 V ---------
    curves = [clean(to_data(sample_path(d["items"]), FIG29)) for d in red_paths(page, FIG29["clip"])]
    assert len(curves) == 3, f"expected 3 capacitance curves, found {len(curves)}"
    curves.sort(key=lambda c: c[-1, 1])                    # C_rss < C_oss < C_iss at 40 V
    for name, c in zip(("rss", "oss", "iss"), curves):
        c = c[(c[:, 1] < 99.0) & (c[:, 0] >= 0)]           # drop the part clipped at the 100 pF frame
        write(f"2n7000_microchip_{name}.csv", c, "V_DS [V], C [pF]; V_GS = 0, f = 1 MHz (Fig. 2-9)")

    # --- Fig 2-12: the 40 V curve is one path; the 10 V curve shares its
    # first segment up to the plateau, then is a separate straight line ---
    paths = red_paths(page, FIG212["clip"])
    full = max(paths, key=lambda d: d["rect"].width)
    branch = min(paths, key=lambda d: d["rect"].width)
    q40 = clean(to_data(sample_path(full["items"]), FIG212))
    b10 = clean(to_data(sample_path(branch["items"]), FIG212))
    q10 = np.vstack([q40[q40[:, 0] < b10[0, 0]], b10])
    write("2n7000_microchip_qg_40V.csv", q40, "Q_G [nC], V_GS [V]; V_DS = 40 V (Fig. 2-12)")
    write("2n7000_microchip_qg_10V.csv", q10, "Q_G [nC], V_GS [V]; V_DS = 10 V (Fig. 2-12)")


if __name__ == "__main__":
    main()
