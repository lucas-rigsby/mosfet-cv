PY ?= python3

.PHONY: setup test figs spice tcad report all clean

setup:            ## create .venv and install the package + dev deps
	$(PY) -m venv .venv && . .venv/bin/activate && pip install -e ".[dev]"

test:
	$(PY) -m pytest -q

figs:             ## regenerate every figure that has its inputs available
	cd scripts && for s in 01_mos_cv 02_field_profile 03_dmos_caps; do $(PY) $$s.py || exit 1; done
	-cd scripts && $(PY) 04_varactor_profile.py
	-cd scripts && $(PY) 05_fit_2n7000.py
	-cd scripts && $(PY) 06_spice_compare.py
	-cd scripts && $(PY) 07_gate_charge.py
	-cd scripts && $(PY) 08_tcad_figures.py
	-cd scripts && $(PY) 10_fit_vdmos.py
	-cd scripts && $(PY) 09_spice_models.py

spice:            ## run all ngspice decks (outputs in data/)
	cd spice && for f in cap_sweep gate_charge cs_amp switching; do ngspice -b $$f.cir; done

tcad:             ## DEVSIM runs (~1 min) + TCAD figures; needs pip install devsim
	$(PY) tcad/mos1d.py
	$(PY) tcad/dmos_cell.py
	cd scripts && $(PY) 08_tcad_figures.py

report:           ## build report/main.pdf (needs MacTeX or BasicTeX + IEEEtran)
	cd report && pdflatex -interaction=nonstopmode main && bibtex main && pdflatex -interaction=nonstopmode main && pdflatex -interaction=nonstopmode main

all: test tcad figs report

clean:
	rm -f report/*.aux report/*.log report/*.bbl report/*.blg report/*.out
