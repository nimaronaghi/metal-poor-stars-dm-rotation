# Two ways to reproduce the study.
#
#   make results        Rerun the calibration step (03: models, resampling, intervals, ML grid, robustness)
#                       from the derived tables in data/derived and redraw the figures that need no particle
#                       data (~50 min). The replication, direct-detection and mixture results need the
#                       particle catalogues and are rebuilt only by `make full`.
#   make full AURIGA=/path/to/auriga_public_or.zip
#                       Everything from the Auriga snapshots (~250 GB in, ~7 GB of compact catalogues out).
#
#   make test / make lint / make check (fresh fast run compared with the committed results)
#   make manifest      Rewrite MANIFEST.sha256 after regenerating data/derived or results
PY ?= python
AURIGA ?= data/raw/auriga_public
CAT ?= cache/catalogues
MEM ?= cache/membership

.PHONY: results full catalogues membership tables replication calibration detection mixture figures \
        figures-data test lint check manifest

results: calibration figures-data

# serial order matters: the calibration step reads the mixture fits for its configuration matrix
full: catalogues membership tables replication mixture detection calibration figures

catalogues:
	$(PY) scripts/01_extract_catalogues.py --source $(AURIGA) --out $(CAT) --epochs all --workers 2

membership:
	$(PY) scripts/01b_host_membership.py --source $(AURIGA) --out $(MEM)

tables:
	$(PY) scripts/02_build_tables.py --catalogues $(CAT) --membership $(MEM) --workers 3

replication:
	$(PY) scripts/02b_replicate_bozorgnia2019.py --catalogues $(CAT) --membership $(MEM)

calibration:
	$(PY) scripts/03_calibration.py

detection:
	$(PY) scripts/04_direct_detection.py --catalogues $(CAT)

mixture:
	$(PY) scripts/06_dilution_model.py --catalogues $(CAT)

figures:
	$(PY) scripts/05_figures.py --catalogues $(CAT)

figures-data:
	$(PY) scripts/05_figures.py --only fig02 fig03 fig04 fig05 fig06 fig07 fig08 fig09 fig10

test:
	$(PY) -m pytest

lint:
	$(PY) -m ruff check src scripts tests tools

check:
	$(PY) scripts/03_calibration.py --fast --n-boot 50 --n-perm 50 --out ci_results
	$(PY) tools/check_results.py results ci_results

manifest:
	$(PY) tools/manifest.py
