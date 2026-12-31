# NANOGrav 15-yr vs the EMD channel of S251112cm.  `make all` reproduces everything (about 4-5 h on 4 cores, <= 2 template jobs at once if RAM < 8 GB).
PY  = OMP_NUM_THREADS=1 .venv/bin/python
PYC = .venv-ceffyl/bin/python
VARIANTS = main sinc2q sinc2 nf5 nf10 nf20 nf30 v11hd v2cp centre nearest nudamp

all: step0 c1 templates c8 ul c2 emd tables plots

venv:
	python3 -m venv .venv && .venv/bin/pip install -r requirements.txt
	python3 -m venv .venv-ceffyl && .venv-ceffyl/bin/pip install -r requirements-ceffyl.txt

data:
	./scripts/fetch_nanograv.sh

step0:
	./scripts/step0_reference.sh

c1: data
	$(PY) analysis/c1_background.py
	$(PYC) analysis/c1_ceffyl_check.py

templates:
	$(PY) analysis/templates.py test
	$(PY) analysis/templates.py run 100 & $(PY) analysis/templates.py run 250 & $(PY) analysis/templates.py run 500 & wait
	$(PY) analysis/templates.py nu

c8:
	$(PY) analysis/c8_template_convergence.py
	$(PY) analysis/c8_nodes_mu95.py
	$(PY) analysis/c8_nodes_decay.py

ul: data
	$(PY) analysis/run_ul_line.py

c2: data
	$(PY) analysis/c2_injection.py

emd: templates
	$(PY) analysis/run_emd.py $(VARIANTS) --procs 4

tables:
	$(PY) analysis/make_tables.py

plots:
	$(PY) analysis/plots.py
	$(PY) analysis/plots.py --ru

.PHONY: all venv data step0 c1 templates c8 ul c2 emd tables plots
