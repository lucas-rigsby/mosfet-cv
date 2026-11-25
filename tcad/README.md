# Phase 5 - 2D TCAD of a DMOS cell (DEVSIM)

Cite DEVSIM as [sanchez2022] and the 2D C_gd precedent as [shenai1991].
Keys refer to `report/refs.bib`.

Goal: compute C_gs, C_gd, C_ds vs V_DS from a 2D device structure and show
*why* C_rss collapses (drift-surface depletion + JFET-region pinch-off), which
the 1D model in `mosfetcv.analytical.cgd_overlap` cannot capture.

## Install (macOS, Apple Silicon or Intel)
```
pip install devsim        # or: pip install -e ".[tcad]"
brew install gmsh         # mesher (or pip install gmsh)
```

## Plan
1. **Start from a known-good example.** Run DEVSIM's own MOS/diode examples
   unchanged first (see the DEVSIM docs and the `devsim/devsim` GitHub repo's
   examples folder). Don't write a new device until a stock one runs.
2. **1D MOS capacitor in DEVSIM** - reproduce `fig_mos_cv` from
   `mosfetcv.poisson1d`. This is your cross-check that DEVSIM is set up
   correctly (same doping, t_ox -> same C-V within ~1 %).
3. **2D planar DMOS half-cell** (`dmos_cell.py`): n+ substrate | n- drift |
   p-body well | n+ source | gate oxide | poly gate over channel + drift.
   Seed doping/geometry from the Phase 4 fit (`scripts/05_fit_2n7000.py`).
4. **Bias sweep:** V_GS = 0, V_DS 0 -> 40 V (DC continuation in small steps),
   small-signal AC at 1 MHz at each point -> admittance matrix -> C_ij.
   Multiply per-unit-width results by the effective gate periphery.
5. **Calibrate** drift doping / overlap length to the datasheet, then plot
   the depletion edge and potential at 0, 5, 25 V for the report figure.

## Fallback
If the 2D cell eats more than ~2 weeks, use `Poisson1D` with a nonuniform
`N_net(x)` for the drift region instead and say so in the report.
