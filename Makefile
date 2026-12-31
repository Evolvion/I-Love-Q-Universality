PYTHON ?= python3
VERIFY := $(PYTHON) -B theory/mechanism/verify_unified.py

.PHONY: check formal certificates examples papers web web-check web-figures

check:
	$(PYTHON) -B checks/verify.py
	$(PYTHON) -B validation/archived.py
	$(PYTHON) -B validation/j_branch.py
	$(PYTHON) -B validation/public_case/compare.py
	$(PYTHON) -B guide/material.py --check
	$(PYTHON) -B guide/sources.py --check
	node guide/test.js
	node guide/review-test.js

formal:
	$(MAKE) -C lean formal

certificates:
	$(PYTHON) -B theory/sign.py
	$(VERIFY) --section symbolic
	$(VERIFY) --section forward
	$(VERIFY) --section integer
	$(VERIFY) --section surface
	$(VERIFY) --section models
	$(VERIFY) --section limits --refined
	$(VERIFY) --section rank
	$(VERIFY) --section baryons --refined
	$(VERIFY) --section layers --refined
	$(VERIFY) --section material

examples:
	$(PYTHON) -B validation/independent_layer.py SLy theory/mechanism/layers/SLy22.txt
	$(PYTHON) -B validation/independent_layer.py SLy theory/mechanism/layers/SLy04.txt
	$(PYTHON) -B validation/layer_scales.py
	$(PYTHON) -B validation/sequence/replay.py
	$(PYTHON) -B validation/stress/run.py
	$(PYTHON) -B validation/public_case/compare.py --solve

papers:
	$(PYTHON) -B build.py
	$(PYTHON) -B build.py --check

web-figures:
	mkdir -p paper/figures
	$(PYTHON) -B paper/scripts/figure1.py
	$(PYTHON) -B paper/scripts/figure2.py

web: web-figures
	$(PYTHON) -B guide/sources.py
	$(PYTHON) -B guide/reader.py

web-check: web-figures
	$(PYTHON) -B guide/sources.py --check
	$(PYTHON) -B guide/reader.py --check
	node guide/review-test.js
