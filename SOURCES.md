# Sources and where they are used

Every source this project relies on, the exact place it is used, and how its
bibliographic details were checked. Keys match `report/refs.bib`; the same
keys appear in [brackets] in code comments and docstrings. All sources in
the first table are cited in `report/main.tex`.

| Key | Source | Used for | Where in the repo |
|---|---|---|---|
| `sze2007` | Sze & Ng, *Physics of Semiconductor Devices*, 3rd ed., 2007 | MOS depletion electrostatics, abrupt junction, exact Q_s(ψ_s) used as the test reference, ε_r values; quasi-Fermi carrier statistics for the zero-current TCAD model | `analytical.py`, `poisson1d.exact_surface_charge`, `constants.py`, `tests/test_poisson.py`, `tcad/devsim_setup.py` |
| `taur2009` | Taur & Ning, *Fundamentals of Modern VLSI Devices*, 2nd ed., 2009 | MOS capacitor, threshold voltage | `analytical.py` |
| `nicollian1982` | Nicollian & Brews, *MOS Physics and Technology*, 1982 | High-frequency C–V assumption (minority carriers frozen) | `poisson1d.Poisson1D.surface_capacitance` |
| `selberherr1984` | Selberherr, *Analysis and Simulation of Semiconductor Devices*, 1984 | Damped Newton iteration on a nonuniform grid | `poisson1d.py` |
| `altermatt2003` | Altermatt et al., J. Appl. Phys. 93(3), 1598–1604, 2003 | n_i = 9.65e9 cm⁻³ at 300 K | `constants.ni_si` |
| `schroder2006` | Schroder, *Semiconductor Material and Device Characterization*, 3rd ed., 2006 | Differential C–V doping profiling, N(W) from d(1/C²)/dV | `extraction.doping_profile_from_cv`, `scripts/04_varactor_profile.py` |
| `baliga2019` | Baliga, *Fundamentals of Power Semiconductor Devices*, 2nd ed., 2019 | Planar VDMOS cell structure used for the 2D TCAD geometry; parallel-plane breakdown BV = 5.34e13·N_D^(−3/4) (ch. 3) | `analytical.breakdown_voltage_parallel_plane`, `scripts/05_fit_2n7000.py`, `tcad/dmos_cell.py` |
| `shenai1991` | Shenai, Electron. Lett. 27(3), 280–282, 1991 | 2D origin of nonlinear C_gd in vertical DMOS; why the 1D model over-predicts C_rss at high V_DS - what the 2D TCAD reproduces | `analytical.cgd_overlap`, `tcad/dmos_cell.py`, `scripts/08_tcad_figures.py` |
| `scott1991` | Scott, Franz & Johnson, IEEE Trans. Power Electron. 6(2), 192–198, 1991 | Precedent for physics-based nonlinear power-MOSFET capacitance models with extracted parameters | `extraction.py`, report intro |
| `budihardjo1995` | Budihardjo & Lauritzen, IEEE Trans. Power Electron. 10(3), 379–387, 1995 | Same as above (lumped-charge model, parameter extraction) | `extraction.py`, report intro |
| `microchip_2n7000` | Microchip 2N7000 data sheet DS20005695A, 2021 | Second-vendor comparison (different die): Fig. 2-9 capacitance curves (down to 0.2 V) and Fig. 2-12 gate charge, extracted from the PDF's vector paths. Run any script with it by setting `VENDOR = "microchip"` in `scripts/_common.py` | `scripts/00_extract_microchip_datasheet.py`, `data/digitized/2n7000_microchip_*.csv`, report §IV |
| `pymupdf` | Artifex, PyMuPDF | Reading curve paths out of the datasheet PDFs | `scripts/00_extract_onsemi_datasheet.py`, `scripts/00_extract_microchip_datasheet.py`, `scripts/04` input |
| `onsemi_2n7000` | onsemi 2N7000/2N7002/NDS7002A data sheet NDS7002A/D, Rev. 11, 2025 | Fig. 9 C_iss/C_oss/C_rss (1–50 V) and Fig. 10 gate charge (V_DS = 25 V), extracted from the PDF's vector paths. **The data sheet we compare against** (VENDOR in `scripts/_common.py`): Phase 4 fit, Table I, TCAD width scaling, and the check of onsemi's own SPICE model; capacitance test conditions (V_GS = 0, f = 1 MHz); typical V_GS(th) = 2.1 V and 60 V rating in the placeholder SPICE model; switching-test circuit values; onsemi's 2N7000 SPICE model (2N7000.REV0.LIB, Symmetry MODPEX, 2004; license-restricted, git-ignored as `spice/models/2n7000_vendor.lib`) | `data/digitized/`, `spice/cap_sweep.cir`, `spice/switching.cir`, `spice/models/2n7000_vdmos_guess.lib`, `scripts/03`, `05`, `06`, `08`, `09`, `10`, `tcad/calibrate.py`, `scripts/00_extract_onsemi_datasheet.py`, `data/digitized/2n7000_onsemi_*.csv`, report §IV–V and Table I |
| `philips_2n7000` | Philips 2N7000 product specification, Rev. 03, 2000 | Second-vendor comparison (different die, same part number) | `data/digitized/`, Table I |
| `skyworks_smv123x` | Skyworks SMV123x data sheet 200058AB, 2026 (product discontinued) | Varactor C–V table (Table 4, SMV1234 typical) for the profiling check; checked against Table 3 at 1, 3, 6 V | `data/digitized/smv1234_ct_vr.csv`, `scripts/04_varactor_profile.py` |
| `vishay_an608a` | Vishay AN608A, gate charge | C_iss/C_oss/C_rss ↔ C_gs/C_gd/C_ds definitions; Miller plateau interpretation | `analytical.dmos_capacitances`, `spice/gate_charge.cir` |
| `ir_an944` | International Rectifier AN-944, gate charge | Gate-charge test method (constant gate current) | `spice/gate_charge.cir` |
| `razavi2017` | Razavi, *Design of Analog CMOS ICs*, 2nd ed., 2017 | Miller effect, common-source bandwidth | `spice/cs_amp.cir`, report §V |
| `ngspice47` | ngspice User's Manual v47, 2026 (the version installed) | Circuit simulator; VDMOS model and its Cgdmin/Cgdmax/A parameters | `spice/` |
| `numpy2020` | Harris et al., Nature 585, 357–362, 2020 | Arrays, numerics | whole package |
| `scipy2020` | Virtanen et al., Nature Methods 17(3), 261–272, 2020 | Banded linear solver, least-squares fit | `poisson1d.py`, `extraction.fit_dmos` |
| `matplotlib2007` | Hunter, Comput. Sci. Eng. 9(3), 90–95, 2007 | All figures | `plotting.py`, `scripts/` |
| `sanchez2022` | Sanchez, J. Open Source Softw. 7(70), 3898, 2022 (DEVSIM) | 1D MOS cross-check and 2D VDMOS simulation | `tcad/devsim_setup.py`, `tcad/mos1d.py`, `tcad/dmos_cell.py`, `tcad/calibrate.py`, `scripts/08_tcad_figures.py`, `tests/test_tcad.py` |

## In `refs.bib` but not used or cited
Kept for reading; cite them only if you actually use them.

| Key | Source | Why it's there |
|---|---|---|
| `grove1965` | Grove, Deal, Snow & Sah, Solid-State Electron. 8(2), 145–163, 1965 | Classic MOS C–V paper (history/background) |
| `ward1978` | Ward & Dutton, IEEE JSSC 13(5), 703–708, 1978 | Charge-conserving SPICE capacitance models; relevant if you discuss why SPICE models C via charge |
| `scharfetter1969` | Scharfetter & Gummel, IEEE TED 16(1), 64–77, 1969 | Discretization for drift-diffusion; only if you do Phase 5 yourself |
| `skyworks_an200315` | Skyworks AN 200315C, varactor SPICE models | Only if you simulate the varactor in SPICE |
| `sky130` | SkyWater SKY130 PDK docs | Only if you do the integrated-device comparison |
| `webplotdigitizer` | Rohatgi, WebPlotDigitizer | Only if someone digitizes a raster plot by hand (e.g. onsemi or Philips); the Microchip curves came from vector paths |

## Verification status
* Journal volume/issue/pages checked against publisher or index records
  (IEEE/Elsevier/AIP metadata, project citation pages) for: shenai1991,
  scott1991, budihardjo1995, sanchez2022, altermatt2003, grove1965,
  ward1978, numpy2020, scipy2020, matplotlib2007.
  **Correction made:** budihardjo1995 is vol. 10, **no. 3**, pp. 379–387
  (an earlier draft said no. 5).
* Baliga's BV_pp = 5.34e13·N^(−3/4) checked against an independent paper
  quoting the same expression; confirm the equation number in ch. 3 of
  your copy if you cite it by number.
* Not re-checked: scharfetter1969 (unused).
* Textbook editions/publishers are standard; add page or chapter numbers in
  the report where you lean on a specific derivation.
* Datasheet revision numbers match the copies found online in Nov 2026.
  **Use the exact revision you download** and update `refs.bib` if it differs.

## Not a source
The placeholder SPICE model, the default `DMOSParams` values and the TCAD
cell geometry/doping in `tcad/dmos_cell.py` are my own starting guesses, not taken from any source beyond what the table
above lists. The report must not present them as results.
