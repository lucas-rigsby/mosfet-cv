# Data

Datasheet PDFs are copyrighted: keep them in `data/datasheets/` locally
(git-ignored) and cite them; commit only your digitized numbers.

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
