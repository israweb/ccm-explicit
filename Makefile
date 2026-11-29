PY ?= python3

.PHONY: quick full paper env clean

env:            ## install the pinned Python dependencies
	$(PY) -m pip install -r requirements.txt

# build/ is a flat scratch copy of src/ + certificates/ + data/ (the layout the scripts were written for);
# stored results in certificates/ and data/ are never overwritten.
build:
	tools/mkwork.sh

quick:          ## minutes: rerun a representative subset and compare with the stored logs
	rm -rf build && tools/mkwork.sh
	$(PY) tools/runcheck.py tools/quick.tsv

full:           ## everything in tools/full.tsv (many hours on one core; the lambda^2=58..63 finite-section certificates dominate)
	rm -rf build && tools/mkwork.sh
	$(PY) tools/runcheck.py tools/full.tsv

paper:          ## compile paper/main.pdf (needs latexmk + a TeX Live with amsart, natbib, cleveref, microtype)
	cd paper && latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex

clean:
	rm -rf build
	cd paper && latexmk -C >/dev/null 2>&1 || true
