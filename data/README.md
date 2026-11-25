# Data

Datasheet PDFs are copyrighted: keep them in `data/datasheets/` locally
(git-ignored) and cite them; commit only your digitized numbers.

## Microchip 2N7000 - already extracted (second vendor, for comparison)
`data/digitized/2n7000_microchip_{iss,oss,rss}.csv` and `..._qg_{10,40}V.csv`
come straight from the vector paths of Microchip DS20005695A (Figs. 2-9 and
2-12) via `python scripts/00_extract_microchip_datasheet.py` (needs
`pip install pymupdf` and the PDF at
`data/datasheets/microchip_2n7000_DS20005695A.pdf`). The overlay check on
the original figure matched every curve. Note: above ~10 V Microchip drew
C_rss as a straight line to ~0.9 pF, a smoothed sketch, not measured physics.

## onsemi 2N7000 (the datasheet we use) - already extracted
Same die as the onsemi SPICE model. Selected by `VENDOR` in `scripts/_common.py`.
`python scripts/00_extract_onsemi_datasheet.py` with the PDF at
`data/datasheets/onsemi_2n7000_NDS7002A-D.pdf`. At 25 V the extracted
curves give 21.1/11.2/4.0 pF against the table's 20/11/4 pF typicals.
Fig. 9 starts at 1 V, so the C_gd doping fit is indicative only, and the
curves are drawn as smooth sketches (straight on log-log).

## Digitized curves (`data/digitized/`)
Two-column CSV, no header (or `#` comments), as exported by
[WebPlotDigitizer](https://automeris.io): `x, y`.

| File | x | y | Source |
|---|---|---|---|
| `2n7000_onsemi_{iss,oss,rss}.csv` | V_DS [V] | C [pF] | onsemi NDS7002A/D Rev. 11, Fig. 9 (1–50 V only) - done, `scripts/00_extract_onsemi_datasheet.py` |
| `2n7000_onsemi_qg_25V_{115,280,500}mA.csv` | Q_G [nC] | V_GS [V] | same, Fig. 10 (V_DS = 25 V) - done |
| `2n7000_philips_{iss,oss,rss}.csv` | | | Philips/Nexperia 2N7000 (different die - different numbers) |
| `bs170_<vendor>_...`, `bss138_<vendor>_...` | | | cross-part check; adapt the script's file prefix |
| `smv1234_ct_vr.csv` | V_R [V] | C_T [pF] | Skyworks SMV123x data sheet 200058AB, Table 4 (SMV1234 typical) - done, copied from the PDF text |

Digitizing tips:
* Calibrate log axes as log in WebPlotDigitizer.
* Take **dense points for V_DS < 2 V** - that is where area and doping separate in the fit.
* Record the test frequency and V_GS (usually 1 MHz, 0 V) in a `#` comment line.

## Generated (git-ignored)
`spice_*.txt` from the ngspice decks, `fit_<vendor>.csv` from `05_fit_2n7000.py`.
