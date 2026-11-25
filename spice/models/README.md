# SPICE models

| File | Source | Status |
|---|---|---|
| `2n7000_vdmos_guess.lib` | hand-written | **unfitted** starting guesses so the netlists run |
| `2n7000_vendor.lib` | *you add it* (git-ignored) | onsemi `2N7000.REV0.LIB`: a `.subckt 2N7000 D G S` (Symmetry MODPEX, level-1 MOSFET + diode network for nonlinear C_gd). `scripts/_spice.py` swaps it into the decks as `X1 d g s 2N7000` - no deck edits needed |
| `2n7000_vdmos_fit.lib` | `scripts/10_fit_vdmos.py` | VDMOS fitted to the onsemi data sheet: C_gs, C_ds from Phase 4; Cgdmin/Cgdmax/A to C_rss + gate charge; Vto, Kp to the Fig. 10 plateaus. Use as `M2N7000_FIT` (model name `fit` in `scripts/_spice.py`) |

To switch models, edit the two lines marked `MODEL` at the top of each netlist
(`.include` path and the model/subcircuit name). Vendor models are often
`.subckt` wrappers: instantiate them with `X1 d g s 2N7000` instead of `M1 ...`.
Vendor model files are copyrighted - keep them out of the public repo
(`.gitignore` already excludes `*_vendor.lib`).

## SKY130 comparison (integrated device)
Cite the PDK as [sky130] if you include this.
Install the PDK with `pip install volare` (`volare enable --pdk sky130 <version>`)
or open_pdks, then `.lib <pdk>/libs.tech/ngspice/sky130.lib.spice tt` and
instantiate `sky130_fd_pr__nfet_01v8` (W/L in um). Reuse `cap_sweep.cir`'s
AC method with V_DS limited to 1.8 V, and report fF/um^2 next to the
2N7000's pF.
