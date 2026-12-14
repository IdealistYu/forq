# Reproduction entry points.  Activate the environment first: conda activate forq
PY ?= python

.PHONY: smoke check scope experiments extras oracle all

smoke:            ## one repetition of every method on bitflip3 (about 20 seconds)
	$(PY) tests/smoke.py

check:            ## validate subjects, analyzer vs Aer, preparation circuits
	$(PY) tests/check_subjects.py | tee results/validation.log
	$(PY) tests/check_prep.py
	$(PY) tests/check_extras.py          # programs outside the candidate pool -> results/validation_extras.json

scope:            ## apply the inclusion criterion -> results/scope.json
	$(PY) scripts/scope.py

experiments:      ## fuzzing runs on the ten main subjects (resumable; hours on a multi-core machine)
	$(PY) scripts/run.py main
	$(PY) scripts/run.py quanfuzz
	$(PY) scripts/run.py shots

extras:           ## the larger subject and the statistics of the programs outside the pool
	$(PY) scripts/extras.py
	$(PY) scripts/run.py surface

oracle:           ## sampling oracle on the archives of all runs
	$(PY) scripts/oracle.py
	$(PY) scripts/oracle.py --subjects surface17 --src surface --procs 8

all: check scope experiments extras oracle
