# Phase 5 - 2D TCAD of a DMOS cell (DEVSIM)

Cite DEVSIM as [sanchez2022]; the 2D C_gd precedent is [shenai1991]; the
planar VDMOS structure follows [baliga2019]. Keys refer to `report/refs.bib`.

## What's here (all runs)
| File | What it does | Runtime |
|---|---|---|
| `devsim_setup.py` | Shared setup: forces DEVSIM to use the same ε_r = 11.7 and n_i = 9.65e9 cm⁻³ as `mosfetcv` (DEVSIM's helpers default to 11.1 and 1e10); zero-current quasi-Fermi Poisson model | - |
| `mos1d.py` | 1D MOS capacitor in DEVSIM vs `mosfetcv.poisson1d`, LF C–V | ~1 s |
| `dmos_cell.py` | 2D planar VDMOS half-cell; C_iss/C_oss/C_rss vs V_DS 0–40 V; depletion snapshots at 0/5/25 V | ~1–2 min |

```bash
pip install devsim          # or: pip install -e ".[tcad]"
make tcad                   # runs both, then scripts/08_tcad_figures.py
```
If `import devsim` fails with a BLAS/LAPACK message on macOS:
`brew install openblas` and
`export DEVSIM_MATH_LIBS=$(brew --prefix openblas)/lib/libopenblas.dylib`.

## Results so far (with the placeholder geometry/doping)
* 1D cross-check: DEVSIM and the in-house solver agree to a median 0.02 %
  (max 1.1 %, at the sharp LF threshold step) over 345 bias points.
* 2D: C_rss falls ~20x from 0 to 40 V; terminal charge is conserved to
  ~1e-11 (relative) at every bias.
* 2D vs 1D lumped model: TCAD C_oss and C_rss drop faster - the JFET region
  between neighbouring body wells pinches off (`fig_tcad_depletion`), which
  the 1D model can't represent.

## Modelling choices to state in the report
1. **Zero-current (quasi-Fermi) approximation instead of full drift-diffusion.**
   Off state (V_GS = 0, body-drain junction reverse biased): leakage is
   negligible, so electrons in the drift/substrate sit at the drain's
   quasi-Fermi level and holes (and source electrons) at the source's.
   Poisson's equation is solved with those fixed. Full drift-diffusion was
   tried: on this mesh its Newton iteration cycles at round-off level.
2. **Quasi-static capacitance**, C_ij = dQ_i/dV_j from ±20 mV bias steps.
   Holes supplied by the p-body follow the signal, as at the 1 MHz datasheet
   frequency.
3. **Terminal charge assignment**: gate charge from Gauss's law at the gate;
   drain charge = electrons in the drift/substrate; source = holes + source
   electrons. Their sum is checked every step.
4. **Gate** is n+ poly, modelled as a 0.597 V work-function offset on the
   oxide contact.
5. **Mesh**: keep cell aspect ratios ≤ ~5 (DEVSIM's tensor mesher makes
   right triangles; flat ones broke convergence). 10 nm minimum spacing.
6. **Width scaling**: results are per cm of half-cell width; one width factor
   is fitted to the datasheet (or set by C_iss(25 V) = 20 pF until you have
   digitized data). The voltage *dependence* is the prediction.

## Geometry/doping are placeholders
The constants at the top of `dmos_cell.py` are plausible 60 V values, not
2N7000 data (unpublished). Calibrate:
1. Set `N_EPI` to your Phase 4 extracted drift doping.
2. Adjust `HALF_PITCH - BODY_EDGE` (the JFET half-width) until C_rss(V_DS)
   matches the datasheet shape, after width scaling.
3. Report the calibrated values and how sensitive C_rss is to each - that
   sensitivity study is a good report paragraph.
