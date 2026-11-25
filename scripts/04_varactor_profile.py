"""Phase 3: doping profile of the SMV1234 hyperabrupt varactor from its C-V table
[skyworks_smv123x], using differential C-V profiling [schroder2006].

Input: data/digitized/smv1234_ct_vr.csv with columns V_R [V], C_T [pF]
(type the datasheet's typical-capacitance table in by hand - no digitizing needed).
The junction area is not published, so the profile is reported per unit A^2.
"""
import sys

import matplotlib.pyplot as plt
import numpy as np

from _common import DIGITIZED, save
from mosfetcv.extraction import doping_profile_from_cv, load_digitized
from mosfetcv.plotting import IEEE_COL, SERIES, use_style

path = DIGITIZED / "smv1234_ct_vr.csv"
if not path.exists():
    sys.exit(f"missing {path.relative_to(DIGITIZED.parents[1])} - see data/README.md")

V, C = load_digitized(path, y_scale=1e-12)
W, N = doping_profile_from_cv(V, C, area=1.0, smooth=3)   # area-normalised

use_style()
f, (a1, a2) = plt.subplots(2, 1, figsize=(IEEE_COL, 4.2))
a1.plot(V, 1 / C**2 * 1e-24, "o-", ms=3, color=SERIES[0])
a1.set_xlabel(r"$V_R$ (V)")
a1.set_ylabel(r"$1/C^2$ (pF$^{-2}$)")
a1.set_title("Straight line = uniform doping; curvature = hyperabrupt", loc="left")
a2.semilogy(W, N, "o-", ms=3, color=SERIES[1])
a2.set_xlabel(r"$W \cdot A$ (arb.)")
a2.set_ylabel(r"$N \cdot A^2$ (arb.)")
f.tight_layout()
save(f, "fig_varactor_profile")
