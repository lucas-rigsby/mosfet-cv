PY ?= python3

.PHONY: setup test figs spice report all clean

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

spice:            ## run all ngspice decks (outputs in data/)
	cd spice && for f in cap_sweep gate_charge cs_amp switching; do ngspice -b $$f.cir; done

report:           ## build report/main.pdf (needs MacTeX or BasicTeX + IEEEtran)
	cd report && pdflatex -interaction=nonstopmode main && bibtex main && pdflatex -interaction=nonstopmode main && pdflatex -interaction=nonstopmode main

all: test figs report

clean:
	rm -f report/*.aux report/*.log report/*.bbl report/*.blg report/*.out
