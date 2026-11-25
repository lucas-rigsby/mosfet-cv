# Data

Datasheet PDFs are copyrighted: keep them in `data/datasheets/` locally
(git-ignored) and cite them; commit only your digitized numbers.

## Microchip 2N7000 (the datasheet we use) - already extracted
`data/digitized/2n7000_microchip_{iss,oss,rss}.csv` and `..._qg_{10,40}V.csv`
come straight from the vector paths of Microchip DS20005695A (Figs. 2-9 and
2-12) via `python scripts/00_extract_microchip_datasheet.py` (needs
`pip install pymupdf` and the PDF at
`data/datasheets/microchip_2n7000_DS20005695A.pdf`). The overlay check on
the original figure matched every curve. Note: above ~10 V Microchip drew
C_rss as a straight line to ~0.9 pF, a smoothed sketch, not measured physics.

## Digitized curves (`data/digitized/`)
Two-column CSV, no header (or `#` comments), as exported by
[WebPlotDigitizer](https://automeris.io): `x, y`.

| File | x | y | Source |
|---|---|---|---|
| `2n7000_onsemi_iss.csv` | V_DS [V] | C_iss [pF] | onsemi 2N7000/2N7002/NDS7002A datasheet, capacitance vs V_DS figure |
| `2n7000_onsemi_oss.csv` | V_DS [V] | C_oss [pF] | same |
| `2n7000_onsemi_rss.csv` | V_DS [V] | C_rss [pF] | same |
| `2n7000_philips_{iss,oss,rss}.csv` | | | Philips/Nexperia 2N7000 (different die - different numbers) |
| `bs170_<vendor>_...`, `bss138_<vendor>_...` | | | cross-part check; adapt the script's file prefix |
| `smv1234_ct_vr.csv` | V_R [V] | C_T [pF] | Skyworks SMV123x data sheet - **type in the typical-capacitance table**, no digitizing needed |

Digitizing tips:
* Calibrate log axes as log in WebPlotDigitizer.
* Take **dense points for V_DS < 2 V** - that is where area and doping separate in the fit.
* Record the test frequency and V_GS (usually 1 MHz, 0 V) in a `#` comment line.

## Generated (git-ignored)
`spice_*.txt` from the ngspice decks, `fit_<vendor>.csv` from `05_fit_2n7000.py`.
