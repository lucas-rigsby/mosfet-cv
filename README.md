# mosfet-cv

**Voltage-dependent capacitance of a discrete power MOSFET (2N7000)**

Lucas Rigsby, Zara Hayat, Kaylee Meier<br>
Department of Electrical and Computer Engineering, The George Washington University

The gate–drain capacitance of the 2N7000 drops from about 20 pF to 4 pF as the
drain voltage goes from 1 V to 25 V. This project models that behavior,
starting with the electrostatics of a MOS capacitor and ending with its effect
on amplifier bandwidth and switching time. Each model was compared with an
exact solution, an independent simulator, or the onsemi data sheet before the
next one was built on it.

This repository holds the simulation code and data needed to reproduce the
results. The analysis is written up separately in the report *Voltage-Dependent
Capacitance of a Discrete Power MOSFET: From Poisson's Equation to the
Datasheet* (L. Rigsby, Z. Hayat and K. Meier, The George Washington University,
2026). Its LaTeX source is in `report/`.

## Summary of results

| Part | Result |
|---|---|
| 1D Poisson solver | Surface charge $`Q_s(\psi_s)`$ within 0.08 % of the exact uniform-doping solution at $`10^{17}\,\mathrm{cm^{-3}}`$. DEVSIM agrees to 0.02 % (median) over 345 bias points. |
| Data-sheet extraction | Curves read from the vector paths in the onsemi PDF. At $`V_{DS}=25`$ V they give $`C_{iss}, C_{oss}, C_{rss}`$ = 21.1, 11.2, 4.0 pF; the data sheet lists 20, 11 and 4 pF typical. |
| Physical fit | $`C_{gs}`$ = 17.5 pF (the onsemi SPICE model uses 17.9 pF). Drift doping $`N_D = (6.3\text{–}8.6)\times10^{15}\,\mathrm{cm^{-3}}`$ for $`t_{ox}`$ = 60–70 nm, which is the oxide range that gives a breakdown voltage of at least 60 V. |
| 2D device simulation | A calibrated DMOS cell with a 4 µm JFET half-width fits all three data-sheet curves to 14 % rms. |
| Circuits | A gain-10 amplifier has a third of the bandwidth at $`V_{DS}`$ = 2 V that it has at 25 V. The onsemi SPICE model turns on in 25 ns against a 10 ns data-sheet limit; the VDMOS model fitted here turns on in 7.3 ns. |

<p align="center">
  <img src="figs/fig_mos_cv.png" width="45%" alt="Analytical MOS capacitor C-V">
  <img src="figs/fig_tcad_dmos_caps.png" width="45%" alt="Calibrated 2D TCAD capacitances vs the onsemi data sheet">
</p>

## Models

### 1. Analytical MOS capacitor (depletion approximation)

In depletion, a p-type substrate holds a uniform charge $`-qN_A`$. Gauss's law then gives

```math
E(x) = \frac{qN_A}{\varepsilon_s}(W-x), \qquad W = \sqrt{\frac{2\varepsilon_s\psi_s}{qN_A}},
```

and the surface potential is set by the gate voltage through

```math
V_G - V_{FB} = \psi_s + \gamma\sqrt{\psi_s}, \qquad \gamma = \frac{\sqrt{2q\varepsilon_s N_A}}{C'_{ox}} .
```

The oxide and the depletion layer are in series. The capacitance per unit area, and the total
capacitance of a gate of area $`A`$, are

```math
C'(V_G) = \frac{\varepsilon_{ox}}{t_{ox}}\left[1+\frac{\varepsilon_{ox}W(V_G)}{\varepsilon_s t_{ox}}\right]^{-1}, \qquad C(V_G) = A\,C'(V_G).
```

Strong inversion starts at $`\psi_s = 2\phi_B`$, with $`\phi_B = (kT/q)\ln(N_A/n_i)`$, so

```math
V_T = V_{FB} + 2\phi_B + \frac{\sqrt{4q\varepsilon_s N_A\phi_B}}{C'_{ox}} .
```

Above $`V_T`$, the high-frequency capacitance stays at $`C_{min}`$, where
$`1/C_{min} = 1/C'_{ox} + W_{max}/\varepsilon_s`$. The low-frequency capacitance rises back to $`C'_{ox}`$.
With $`N_A = 10^{17}\,\mathrm{cm^{-3}}`$ (the p-body doping), $`t_{ox}`$ = 65 nm and $`A`$ = 0.033 mm²,
the model gives $`V_{FB} = -0.98`$ V and $`V_T = 2.99`$ V, and $`C`$ goes from 17.5 pF in accumulation
down to 11.4 pF (`scripts/01_mos_cv.py`, `fig_mos_cv`).

### 2. 1D nonlinear Poisson solver

The solver (`src/mosfetcv/poisson1d.py`) solves

```math
\frac{d^2\psi}{dx^2} = \frac{q}{\varepsilon_s}\left(n - p - N_D + N_A\right), \qquad n = n_i e^{\psi/V_t},\quad p = n_i e^{-\psi/V_t}
```

with damped Newton iteration on a geometric grid. Capacitance comes from the linearized
equation. At low frequency both electrons and holes respond to the signal; at high frequency
only the majority carriers do.

### 3. Varactor check

The 2N7000's drain–source capacitance $`C_{ds}`$ comes from the depletion layer of the
p-body/drift pn junction, and the drift doping is worked out from how a capacitance changes
with voltage. A varactor diode is just a voltage-dependent pn junction, with no gate, oxide or
2D geometry. That makes it a good place to test the junction physics and the
capacitance-to-doping calculation on their own before using them on the transistor. The
SMV1234 data sheet also lists C–V as a table of numbers, so no curve had to be extracted.

Differential C–V profiling converts a measured $`C(V_R)`$ into a doping profile:

```math
N(W) = \frac{2}{q\varepsilon_s A^2}\left[\frac{d(1/C^2)}{dV_R}\right]^{-1}, \qquad W = \frac{\varepsilon_s A}{C}.
```

For uniform doping, $`1/C^2`$ is a straight line in $`V_R`$. Curvature means the doping changes
with depth (`extraction.doping_profile_from_cv`, `scripts/04_varactor_profile.py`).

The SMV1234 is a hyperabrupt varactor, and the extracted profile shows that shape. The doping
falls by about a factor of six from the junction to a flat level, then rises again where the
depletion edge reaches the heavily doped substrate (`fig_varactor_profile`). The 2N7000's
$`C_{ds}`$ is also graded: the abrupt-junction formula misses it by 14 %, while a graded
junction fits to 0.7 % (part 4).

The varactor's junction area isn't published, so the doping is only known up to a factor of
$`A^2`$. The check confirms the shape of the profile and the method. It does not give any
absolute numbers, and since it is a different part, it doesn't fix any 2N7000 parameter.

### 4. 2N7000 parameter extraction

The data sheet gives $`C_{iss} = C_{gs}+C_{gd}`$, $`C_{oss} = C_{ds}+C_{gd}`$ and $`C_{rss} = C_{gd}`$,
all measured at $`V_{GS} = 0`$ and 1 MHz. They describe the transistor at that bias only.
Each of the three capacitances is fitted separately (`extraction.fit_decomposed`):

* $`C_{gs}`$ is constant at 17.5 pF (±3.5 %).
* $`C_{ds}`$ follows a graded junction, $`C_{j0}/(1+V_{DS}/V_j)^m`$, with $`m = 0.42`$ and $`V_j = 1.2`$ V (0.7 % rms).
* $`C_{gd}`$ uses the MOS model above applied to the drift region: $`C_{gd} = A_{ov}C'(V_{DS})`$ with $`N_A`$ replaced by $`N_D`$.
  The fit only determines $`A_{ov}^2 N_D`$, so the doping depends on the oxide thickness we assume.
  The parallel-plane breakdown voltage reaches the 60 V rating only for $`t_{ox} \gtrsim 60`$ nm.

At 25 V, the 1D model, extrapolated from 1–2 V, is 1.1× higher than the data. The data start
at 1 V, where the JFET region has already begun to narrow, so the fitted doping is an upper bound.

### 5. 2D device simulation (DEVSIM)

A planar VDMOS half-cell is simulated in the off state with fixed quasi-Fermi levels.
Capacitances are computed quasi-statically as $`C_{ij} = \partial Q_i / \partial V_j`$.
Sweeping the drift doping and the JFET width (`tcad/calibrate.py`) gives the best fit at
$`N_D = 8.6\times10^{15}\,\mathrm{cm^{-3}}`$ with a 4 µm JFET half-width. That cell fits all
three curves to 14 % rms, and its $`C_{rss}`$ drops by 5.2× from 1 V to 25 V (5.0× in the data).
The simulation gives capacitance per unit length of cell. One fitted length, 2.54 cm, scales it
to the whole device; with the 7 µm half-pitch this corresponds to about 0.18 mm² of active area.
The length is a fit parameter and was not measured.

### 6. Circuit impact (ngspice)

In a common-source stage with gain $`A_v`$, the Miller effect gives an input capacitance of

```math
C_{in} = C_{gs} + C_{gd}\,(1 + A_v).
```

For a gain-10 stage driven from 10 kΩ, the input pole is at 87 kHz when $`V_{DS}`$ = 2 V and
at 260 kHz when $`V_{DS}`$ = 25 V. Switching speed depends on the slew rate,

```math
\mathrm{SR} = \frac{dV}{dt} = \frac{I}{C},
```

and on the Miller plateau the drain voltage changes at $`I_G/C_{gd}`$.

| Model | Miller plateau | $`Q_G`$ to 9 V | $`t_{on}`$ / $`t_{off}`$ |
|---|---|---|---|
| onsemi data sheet | 4.4 V | 1.58 nC | ≤ 10 ns / ≤ 10 ns |
| onsemi SPICE model | 5.7 V | 1.57 nC | 25 ns / 8.6 ns |
| VDMOS fitted here (`scripts/10_fit_vdmos.py`) | 4.4 V | 1.73 nC | 7.3 ns / 10.0 ns |

## Validation (`make test`)

There are 15 automated tests. Each item lists the tolerance the test checks, with the measured
value in parentheses where it is tighter.

* Numerical $`Q_s(\psi_s)`$ against the closed-form uniform-doping solution: < 0.2 % (0.08 % at $`10^{17}\,\mathrm{cm^{-3}}`$).
* Linearized low-frequency capacitance against $`-dQ_s/d\psi_s`$ from the DC sweep: < 1 %.
* Limits: $`C \to C'_{ox}`$ in accumulation and low-frequency inversion, and $`C \to C_{min}`$ in high-frequency inversion.
* Mid-depletion capacitance against the depletion approximation: < 5 %.
* Flat-band capacitance against $`\varepsilon_s/L_D`$: < 1 %. Grid refinement changes $`Q_s`$ by < 0.1 % (< 0.07 %).
* DEVSIM 1D MOS capacitor against the Poisson solver: < 2 % maximum (0.02 % median). Runs only when `devsim` is installed.
* Analytical checks: the field integrates to $`\psi_s`$, junction charge neutrality, and the one-sided junction limit.
* Fits on synthetic data recover the known parameters: doping profile within 1 %, and $`C_{gs}`$, $`C_{gd}`$, $`C_{ds}`$ within 2 %.

## Numerical details

**1D Poisson solver** (`src/mosfetcv/poisson1d.py`)

* Unknown: $`\psi(x)`$, the potential relative to the intrinsic level, with Boltzmann statistics at 300 K.
* Boundary conditions: $`\psi(0) = \psi_s`$, which is the swept variable, and the charge-neutral bulk value
  $`V_t\,\mathrm{asinh}(N/2n_i)`$ at depth $`L = 8W_{max} + 20L_D`$ (1.1 µm at $`10^{17}\,\mathrm{cm^{-3}}`$).
* Grid: geometric, first step 0.02 nm, growth ratio 1.03 (about 250 nodes). Distance is scaled by the
  Debye length $`L_D`$ and potential by $`V_t = kT/q`$.
* Newton iteration with a tridiagonal Jacobian and a logarithmic step limiter, continued outward from
  flat band. It stops when $`\max|\Delta\psi| < 10^{-10}V_t`$.
* $`Q_s`$ comes from Gauss's law with a second-order surface flux, and $`V_G = V_{FB} + \psi_s - Q_s/C'_{ox}`$.
* The band bending is swept from $`-0.2`$ V to $`2\phi_B + 0.2`$ V in 241 points.
* Accuracy: $`Q_s`$ is within 0.08 % of the exact solution at $`10^{17}\,\mathrm{cm^{-3}}`$ and 0.6 % at
  $`10^{18}\,\mathrm{cm^{-3}}`$. Halving the first step and the growth rate changes it by less than 0.07 %.

**DEVSIM** (`tcad/`)

* The same $`\varepsilon_r`$ and $`n_i`$ as the Python code (DEVSIM's defaults are 11.1 and $`10^{10}\,\mathrm{cm^{-3}}`$).
* 1D: 0.1 nm spacing at the Si/SiO₂ interface.
* 2D: 10 nm minimum spacing, cell aspect ratio ≤ 5, relative tolerance $`10^{-10}`$, capacitances from ±20 mV
  bias steps. The off state is modeled with fixed quasi-Fermi levels (no current flows), and the terminal
  charges sum to zero within $`10^{-11}`$ at every bias.
* 2D cell: 7 µm half-pitch, 5 µm drift region at $`8.6\times10^{15}\,\mathrm{cm^{-3}}`$ on an n⁺ substrate,
  Gaussian p-body with a $`10^{17}\,\mathrm{cm^{-3}}`$ peak and a junction about 1.5 µm deep, 65 nm oxide,
  n⁺ polysilicon gate. Modeling choices are explained in [`tcad/README.md`](tcad/README.md).

## Reproducing the results

```bash
brew install ngspice          # circuit simulation
make setup                    # .venv + editable install (Python ≥ 3.10)
source .venv/bin/activate
pip install -e ".[tcad,extract]"   # optional: DEVSIM, PyMuPDF
make test                     # validation tests
make tcad                     # DEVSIM 1D cross-check + calibrated 2D cell (~1 min)
python tcad/calibrate.py      # optional: the 2D calibration sweep (~5 min)
make figs                     # all figures -> figs/
cd report && latexmk -pdf main.tex   # optional: build the report (uses figs/)
```

The data-sheet PDFs and the onsemi SPICE model are copyrighted and are not in the repository.
The PDFs (`data/datasheets/`) are only needed to re-extract the curves, and the SPICE model
(`spice/models/2n7000_vendor.lib`) only for the comparison with it. The extracted curves are
in `data/digitized/`, so all fits and figures run without them.

## Repository layout

```
src/mosfetcv/      Python package
  analytical.py      depletion-approximation MOS, junctions, lumped DMOS capacitances
  poisson1d.py       1D nonlinear Poisson solver, mos_cv(), exact Q_s reference
  extraction.py      C-V doping profiling, data-sheet decomposition, fits
  constants.py       SI constants, Si/SiO2 parameters, unit helpers
  plotting.py        IEEE-column figure style
scripts/           00 data-sheet extraction, 01-08 physics and TCAD figures,
                   09 SPICE model comparison, 10 VDMOS fit; _spice.py runs any deck with any model
spice/             ngspice decks; models/ (starting guess, fitted VDMOS)
tcad/              DEVSIM: shared setup, 1D cross-check, 2D DMOS cell, calibration sweep
data/              extracted data-sheet curves (digitized/), simulation outputs
figs/              generated figures (PNG; the scripts also write PDF copies, which are not tracked)
tests/             validation tests
```

## Conventions

* The package uses SI units (m, m⁻³, F/m²). `per_cm3()`, `nm()` and `to_pF()` convert at the edges.
* Band bending $`\psi_s`$ is measured from the bulk. Internally, `Poisson1D` uses the potential relative to the intrinsic level.
* $`n_i = 9.65\times10^{9}\,\mathrm{cm^{-3}}`$ at 300 K, and $`\varepsilon_r`$ = 11.7 for Si and 3.9 for SiO₂, in both the Python code and DEVSIM.
* The figure scripts use the data sheet set by `VENDOR` in `scripts/_common.py` (`onsemi`).
