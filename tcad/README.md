# Phase 5 - 2D TCAD of a DMOS cell (DEVSIM)

Cite DEVSIM as [sanchez2022]; the 2D C_gd precedent is [shenai1991]; the
planar VDMOS structure follows [baliga2019]. Keys refer to `report/refs.bib`.

## What's here (all runs)
| File | What it does | Runtime |
|---|---|---|
| `devsim_setup.py` | Shared setup: forces DEVSIM to use the same ε_r = 11.7 and n_i = 9.65e9 cm⁻³ as `mosfetcv` (DEVSIM's helpers default to 11.1 and 1e10); zero-current quasi-Fermi Poisson model | - |
| `mos1d.py` | 1D MOS capacitor in DEVSIM vs `mosfetcv.poisson1d`, LF C–V | ~1 s |
| `dmos_cell.py` | 2D planar VDMOS half-cell; C_iss/C_oss/C_rss vs V_DS 0–40 V; depletion snapshots at 0/5/25 V. `--n-epi`, `--half-pitch`, `--t-ox`, `--vds`, `--out` override the defaults | ~30 s |
| `calibrate.py` | Sweeps N_EPI × half-pitch at T_OX = 65 nm against the data sheet (one fitted width factor, rms log error) → `data/tcad_calibration.csv` | ~5 min (4 processes) |

```bash
pip install devsim          # or: pip install -e ".[tcad]"
make tcad                   # runs both, then scripts/08_tcad_figures.py
python tcad/calibrate.py    # the calibration sweep (not part of make tcad)
```
`devsim_setup.py` pins BLAS to one thread: on these small meshes threading
only adds contention (a full 2D run took ~13 min multithreaded, ~30 s now).
If `import devsim` fails with a BLAS/LAPACK message on macOS:
`brew install openblas` and
`export DEVSIM_MATH_LIBS=$(brew --prefix openblas)/lib/libopenblas.dylib`.

## Results
* 1D cross-check: DEVSIM and the in-house solver agree to a median 0.02 %
  (max 1.1 %, at the sharp LF threshold step) over 345 bias points.
* 2D: terminal charge is conserved to ~1e-11 (relative) at every bias.
* Calibrated to the onsemi data sheet (N_EPI = 8.6e15 cm⁻³, T_OX = 65 nm,
  half-pitch 7 µm = 4 µm JFET half-width): one width factor (2.54 cm)
  reproduces C_iss, C_oss and C_rss to 14 % rms over 1–40 V. C(1 V)/C(25 V):
  C_rss 5.2 vs 5.0 (data), C_oss 4.2 vs 3.6, C_iss 1.8 vs 1.8.
* 2D vs 1D lumped model: TCAD C_oss and C_rss drop faster - the JFET region
  between neighboring body wells pinches off (`fig_tcad_depletion`), which
  the 1D model can't represent.

## Modeling choices to state in the report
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
4. **Gate** is n+ poly, modeled as a 0.597 V work-function offset on the
   oxide contact.
5. **Mesh**: keep cell aspect ratios ≤ ~5 (DEVSIM's tensor mesher makes
   right triangles; flat ones broke convergence). 10 nm minimum spacing.
6. **Width scaling**: results are per cm of half-cell width; one width factor
   is fitted to the datasheet (VENDOR in `scripts/_common.py`). The voltage
   *dependence* is the prediction.

## Calibration (`calibrate.py`)
N_EPI, the JFET width and T_OX are calibrated; the other constants at the
top of `dmos_cell.py` (body/source profiles, epi thickness) are plausible
60 V values, not 2N7000 data (unpublished).
* T_OX = 65 nm and N_EPI in 6.3–8.6e15 cm⁻³ come from the Phase 4 fit
  (the range whose parallel-plane breakdown meets the 60 V rating).
* The sweep (N_EPI 5e15–1e16 × half-pitch 3.8–8 µm) is best at the top of
  that range with a 4 µm JFET half-width (14.2 %; 6.5 and 7.5 µm half-pitch
  give 14.8 and 14.9 %). N_EPI = 1e16 fits marginally better (13.4 %) but
  its BV (~53 V) misses the rating.
* Sensitivity: a narrow JFET (≤ 1.5 µm half-width) pinches off early and
  C_rss collapses (errors 45–160 %); at N_EPI = 8.6e15 the error stays at
  14–18 % for half-widths 3–5 µm, so the JFET width is bounded below much
  more tightly than above. Lower N_EPI raises the error (5e15: 19–30 %).
