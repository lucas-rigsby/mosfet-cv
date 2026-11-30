# Sources

This file lists the sources the code relies on and where each one is used. The
keys are the ones cited in [brackets] in code comments and docstrings.

## Sources used by the code

| Key | Source | What it is used for | Where |
|---|---|---|---|
| `sze2007` | Sze & Ng, *Physics of Semiconductor Devices*, 3rd ed., 2007 | MOS depletion electrostatics, the abrupt junction, the exact $`Q_s(\psi_s)`$ used as a test reference, $`\varepsilon_r`$ values, and the quasi-Fermi carrier statistics in the zero-current TCAD model | `analytical.py`, `poisson1d.exact_surface_charge`, `constants.py`, `tests/test_poisson.py`, `tcad/devsim_setup.py` |
| `taur2009` | Taur & Ning, *Fundamentals of Modern VLSI Devices*, 2nd ed., 2009 | MOS capacitor and threshold voltage | `analytical.py` |
| `nicollian1982` | Nicollian & Brews, *MOS Physics and Technology*, 1982 | High-frequency C–V, where minority carriers do not follow the signal | `poisson1d.Poisson1D.surface_capacitance` |
| `selberherr1984` | Selberherr, *Analysis and Simulation of Semiconductor Devices*, 1984 | Damped Newton iteration on a nonuniform grid | `poisson1d.py` |
| `altermatt2003` | Altermatt et al., J. Appl. Phys. 93(3), 1598–1604, 2003 | $`n_i = 9.65\times10^{9}\,\mathrm{cm^{-3}}`$ at 300 K | `constants.ni_si` |
| `schroder2006` | Schroder, *Semiconductor Material and Device Characterization*, 3rd ed., 2006 | Differential C–V doping profiling, $`N(W)`$ from $`d(1/C^2)/dV`$ | `extraction.doping_profile_from_cv`, `scripts/04_varactor_profile.py` |
| `baliga2019` | Baliga, *Fundamentals of Power Semiconductor Devices*, 2nd ed., 2019 | Planar VDMOS cell structure for the 2D geometry, and the parallel-plane breakdown voltage $`BV = 5.34\times10^{13}\,N_D^{-3/4}`$ (ch. 3) | `analytical.breakdown_voltage_parallel_plane`, `scripts/05_fit_2n7000.py`, `tcad/dmos_cell.py` |
| `shenai1991` | Shenai, Electron. Lett. 27(3), 280–282, 1991 | The 2D origin of the nonlinear $`C_{gd}`$ in vertical DMOS, which is why the 1D model overestimates $`C_{rss}`$ at high $`V_{DS}`$ | `analytical.cgd_overlap`, `tcad/dmos_cell.py`, `scripts/08_tcad_figures.py` |
| `scott1991` | Scott, Franz & Johnson, IEEE Trans. Power Electron. 6(2), 192–198, 1991 | Earlier physics-based model of nonlinear power-MOSFET capacitance with extracted parameters | `extraction.py` |
| `budihardjo1995` | Budihardjo & Lauritzen, IEEE Trans. Power Electron. 10(3), 379–387, 1995 | Lumped-charge power-MOSFET model with parameter extraction | `extraction.py` |
| `onsemi_2n7000` | onsemi 2N7000/2N7002/NDS7002A data sheet NDS7002A/D, Rev. 11, 2025 | The data sheet the results are compared with (see below) | `data/digitized/2n7000_onsemi_*.csv`, `scripts/00_extract_onsemi_datasheet.py`, `scripts/03`, `05`, `06`, `08`, `09`, `10`, `spice/`, `tcad/calibrate.py` |
| `microchip_2n7000` | Microchip 2N7000 data sheet DS20005695A, 2021 | A second 2N7000 data set: the capacitance curves of Fig. 2-9 (down to 0.2 V) and the gate charge of Fig. 2-12. Set `VENDOR = "microchip"` in `scripts/_common.py` to use it. | `scripts/00_extract_microchip_datasheet.py`, `data/digitized/2n7000_microchip_*.csv` |
| `skyworks_smv123x` | Skyworks SMV123x data sheet 200058AB, 2026 (part discontinued) | The SMV1234 C–V table (Table 4, typical values) for the varactor check, compared with the guaranteed values of Table 3 at 1, 3 and 6 V | `data/digitized/smv1234_ct_vr.csv`, `scripts/04_varactor_profile.py` |
| `vishay_an608a` | Vishay application note AN608A, gate charge | How $`C_{iss}`$, $`C_{oss}`$ and $`C_{rss}`$ relate to $`C_{gs}`$, $`C_{gd}`$ and $`C_{ds}`$, and how to read the Miller plateau | `analytical.dmos_capacitances`, `spice/gate_charge.cir` |
| `ir_an944` | International Rectifier application note AN-944, gate charge | The constant-gate-current test for gate charge | `spice/gate_charge.cir` |
| `razavi2017` | Razavi, *Design of Analog CMOS Integrated Circuits*, 2nd ed., 2017 | Miller effect and common-source bandwidth | `spice/cs_amp.cir` |
| `ngspice47` | ngspice User's Manual, version 47, 2026 | The circuit simulator, including the VDMOS model and its Cgdmin, Cgdmax and A parameters | `spice/` |
| `sanchez2022` | Sanchez, J. Open Source Softw. 7(70), 3898, 2022 (DEVSIM) | 1D MOS cross-check and 2D VDMOS simulation | `tcad/`, `scripts/08_tcad_figures.py`, `tests/test_tcad.py` |
| `pymupdf` | Artifex, PyMuPDF | Reading curve paths out of the data-sheet PDFs | `scripts/00_extract_onsemi_datasheet.py`, `scripts/00_extract_microchip_datasheet.py` |
| `numpy2020` | Harris et al., Nature 585, 357–362, 2020 | Arrays and numerics | the whole package |
| `scipy2020` | Virtanen et al., Nature Methods 17(3), 261–272, 2020 | Banded linear solver and least-squares fits | `poisson1d.py`, `extraction.py` |
| `matplotlib2007` | Hunter, Comput. Sci. Eng. 9(3), 90–95, 2007 | All figures | `plotting.py`, `scripts/` |

### What comes from the onsemi data sheet

* The $`C_{iss}`$, $`C_{oss}`$ and $`C_{rss}`$ curves of Fig. 9 (1–50 V) and the gate-charge curves of Fig. 10
  ($`V_{DS}`$ = 25 V), read from the PDF's vector paths. These drive the parameter fit, the scaling of the
  2D simulation, and the comparison with onsemi's SPICE model.
* The capacitance test conditions, $`V_{GS}`$ = 0 and $`f`$ = 1 MHz.
* The typical threshold voltage of 2.1 V and the 60 V rating, used in the starting-guess SPICE model.
* The resistive switching test circuit.
* onsemi's own 2N7000 SPICE model (`2N7000.REV0.LIB`, generated by Symmetry MODPEX in 2004). Its license
  restricts redistribution, so it is not in the repository; save it as `spice/models/2n7000_vendor.lib`
  to run the comparison.

## Other references

These are mentioned in comments or relevant background, but no result depends on them.

| Key | Source | Relevance |
|---|---|---|
| `philips_2n7000` | Philips 2N7000 product specification, Rev. 03, 2000 | Another vendor's data sheet for the same part |
| `grove1965` | Grove, Deal, Snow & Sah, Solid-State Electron. 8(2), 145–163, 1965 | Early MOS C–V paper |
| `ward1978` | Ward & Dutton, IEEE JSSC 13(5), 703–708, 1978 | Charge-conserving capacitance models in SPICE |
| `scharfetter1969` | Scharfetter & Gummel, IEEE TED 16(1), 64–77, 1969 | Discretization used in full drift-diffusion simulation |
| `skyworks_an200315` | Skyworks application note AN 200315C | SPICE models of the SMV123x varactors |
| `sky130` | SkyWater SKY130 PDK documentation | An integrated MOSFET for comparison with the discrete part |
| `webplotdigitizer` | Rohatgi, WebPlotDigitizer | Digitizing raster plots by hand. Not needed here, since both data sheets' plots are vector graphics. |

## How the references were checked

* Volume, issue and page numbers were checked against publisher or index records for shenai1991,
  scott1991, budihardjo1995, sanchez2022, altermatt2003, grove1965, ward1978, numpy2020, scipy2020
  and matplotlib2007. budihardjo1995 is vol. 10, no. 3, pp. 379–387; an earlier draft had no. 5.
* Baliga's $`BV = 5.34\times10^{13}\,N^{-3/4}`$ matches the same expression quoted in an independent paper.
  The equation number in chapter 3 was not checked.
* scharfetter1969 was not checked, since the code does not use it.
* The data-sheet revisions are the ones available online in November 2026. A different revision may
  have different curves.

## Values that do not come from a source

These are our own estimates:

* the parameters of the starting-guess SPICE model (`spice/models/2n7000_vdmos_guess.lib`), apart from
  the data-sheet values listed above;
* the default `DMOSParams` values in `analytical.py`;
* the body and source doping profiles and the epitaxial thickness of the 2D cell in `tcad/dmos_cell.py`.
  The cell's drift doping, JFET width and oxide thickness come from the parameter fit and the
  calibration sweep.
