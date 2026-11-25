# mosfet-cv

**Voltage-dependent capacitance of a discrete power MOSFET (2N7000), from first principles to the datasheet.**

A ladder of models at increasing fidelity, each checked against the one below it
and against manufacturer data:

| Phase | Model | Status |
|---|---|---|
| 1 | Analytical (Gauss/Poisson, depletion approximation): MOS gate, pn junction, lumped DMOS C_gs/C_gd/C_ds | ✅ `mosfetcv.analytical` |
| 2 | 1D nonlinear Poisson solver (Newton, LF/HF small-signal C–V) | ✅ `mosfetcv.poisson1d`, validated in `tests/` |
| 3 | Varactor check: differential C–V doping profiling (SMV1234) | ✅ done: hyperabrupt profile, N falls ~6x to a flat floor, rises again as depletion reaches the substrate (`fig_varactor_profile`) |
| 4 | 2N7000 parameter extraction from the onsemi curves (`scripts/00_extract_onsemi_datasheet.py`, `05`) | ✅ done: C_gs 17.5 pF; N_D (6.3–8.6)e15 cm⁻³ for t_ox 60–70 nm (60 V rating); 1D C_gd overshoots 1.1× at 25 V. Data start at 1 V, so N_D is an upper estimate. Microchip curves kept for comparison (`VENDOR` in `scripts/_common.py`) |
| 5 | 2D TCAD of a DMOS cell (DEVSIM): 1D cross-check + 2D C_iss/C_oss/C_rss and depletion maps | ✅ calibrated (`tcad/calibrate.py`): N_EPI 8.6e15, 4 µm JFET half-width, 65 nm oxide; all three curves to 14 % rms |
| 6 | Circuit impact in ngspice: capacitance sweep, gate charge, CS-amp bandwidth, switching | ✅ VDMOS model fitted to the onsemi data (`scripts/10`): plateau 4.4 V, t_on/t_off 7.3/10.0 ns (≤ 10 ns); vendor model: C_rss too high < 5 V, t_on 25 ns (`scripts/09`) |
| 7 | IEEE conference report (4 pages incl. appendix) | ✅ full draft with all results (`make report`); ⬜ author email and partners, final read |

## Quick start (macOS)

```bash
brew install ngspice          # SPICE (Phase 6)
make setup                    # .venv + editable install
source .venv/bin/activate
make test                     # validation tests (TCAD test runs if devsim is installed)
make tcad                     # DEVSIM: 1D cross-check + 2D DMOS cell (~1 min)
make figs                     # figures -> figs/ (PDF for LaTeX, PNG for README)
make report                   # needs MacTeX/BasicTeX; or upload report/ + figs/ to Overleaf
```

## Layout

```
src/mosfetcv/
  constants.py     SI constants, Si/SiO2 parameters, unit helpers (cm^-3 <-> m^-3 ...)
  analytical.py    Phase 1: E(x), W(V), C'(V); junctions; DMOSParams + dmos_capacitances
  poisson1d.py     Phase 2: Poisson1D solver, mos_cv(), exact_surface_charge() reference
  extraction.py    Phases 3-4: doping_profile_from_cv, decompose_datasheet, fit_dmos
  plotting.py      IEEE-column figure style
scripts/           00..10: one script per report figure (00: datasheet extraction; 10: VDMOS fit); _spice.py runs decks with any model
spice/             ngspice decks + models/ (unfitted starting-guess VDMOS model)
tcad/              Phase 5: DEVSIM 1D cross-check, 2D DMOS cell, calibration sweep (see tcad/README.md)
data/              digitized datasheet curves (you add), simulation outputs
report/            main.tex (IEEEtran conference) + refs.bib
tests/             validation against exact/limiting results
```

## Conventions
* **SI units everywhere inside the package** (m, m^-3, F/m^2). Convert at the edges
  with `per_cm3()`, `nm()`, `to_pF()` etc.
* Band bending ψ_s is measured from the bulk; `Poisson1D` works with potential
  relative to the intrinsic level internally.
* n_i = 9.65e9 cm^-3 at 300 K (Altermatt 2003). State it in the report.

## Validation already in place (`make test`)
* Numerical Q_s(ψ_s) matches the closed-form uniform-doping solution to < 0.2 %.
* Linearised LF capacitance equals −dQ_s/dψ_s from the DC sweep (< 1 %).
* Limits: C → C_ox in accumulation and LF inversion; HF inversion → depletion-approx C_min.
* Flat-band capacitance equals ε_s/L_D; grid refinement changes Q_s by < 0.1 %.
* Profile extraction recovers a uniform doping to 1 %; DMOS fit recovers known parameters.

## Workflow notes per phase
**Phase 3/4 - data.** See `data/README.md` for file names and what to digitize.
Then `python scripts/04_varactor_profile.py` and
`python scripts/05_fit_2n7000.py onsemi 65` (vendor, assumed t_ox in nm). Every
figure script compares against `VENDOR` in `scripts/_common.py` (onsemi).

**Identifiability (put this in the report).** t_ox and areas trade off exactly, so
areas are "effective". Area and drift doping only separate where C_rss bends from
the oxide plateau into the depletion branch (V_DS ≲ 2 V) - digitize that region
densely. On noisy synthetic data with that region present the fit recovers
doping to ~3 %; without it the doping is unconstrained (the script prints ±%).

**Phase 6 - SPICE.** `spice/models/2n7000_vdmos_guess.lib` is a placeholder so
decks run. Swap in the vendor model and a fitted VDMOS model (see
`spice/models/README.md`). `cs_amp.cir` prints f_-3dB; compare it with the
Miller estimate using C_gd at the operating-point V_DS.

**Phase 5 - TCAD.** `make tcad`; modeling choices and calibration steps are in
`tcad/README.md`. The geometry/doping there are placeholders until you set
them from your Phase 4 fit.

## Sources
Every source used, where it is used, and how its details were checked:
**[`SOURCES.md`](SOURCES.md)**. Citation keys in [brackets] in the code match
`report/refs.bib`, and every source the code relies on is cited in
`report/main.tex`.
