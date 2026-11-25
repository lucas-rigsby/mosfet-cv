"""Phase 6: gate-charge curve from spice/gate_charge.cir (Miller plateau)."""
import shutil
import subprocess
import sys

import numpy as np

from _common import ROOT, save
import matplotlib.pyplot as plt

from mosfetcv.plotting import IEEE_COL, SERIES, use_style

if shutil.which("ngspice") is None:
    sys.exit("ngspice not found - on macOS: brew install ngspice")
subprocess.run(["ngspice", "-b", "gate_charge.cir"], cwd=ROOT / "spice", check=True,
               stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
d = np.loadtxt(ROOT / "data" / "spice_gate_charge.txt", skiprows=1)
qg, vg, vd = d[:, 1], d[:, 2], d[:, 3]

use_style()
f, (a1, a2) = plt.subplots(2, 1, sharex=True, figsize=(IEEE_COL, 3.6))
x = qg * 1e9
a1.plot(x, vg, color=SERIES[0])
a1.set_ylabel(r"$V_{GS}$ (V)")
a1.set_title("Miller plateau: $V_{GS}$ stalls while $V_{DS}$ swings", loc="left", fontsize=7)
a2.plot(x, vd, color=SERIES[1])
a2.set_ylabel(r"$V_{DS}$ (V)")
a2.set_xlabel(r"Gate charge $Q_g$ (nC)")
a2.set_xlim(0, x[vg > 0.98 * vg.max()][0] * 1.15)
f.tight_layout()
save(f, "fig_gate_charge")
