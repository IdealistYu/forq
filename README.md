# Forq: reach-guided fuzzing of dynamic quantum circuits

Forq treats the probability that a test input reaches a measurement-controlled
branch as coverage. For a fixed classical input this probability is a
quadratic form of the input state, so every branch has a ceiling (the largest
eigenvalue of its reach operator). Forq evolves, for every branch, an
input-preparation circuit whose observed reach frequency approaches that
ceiling, using only the classical shot records returned by the backend.

This repository contains the tool, the experiment scripts, the definition
and validation of every subject program, and the raw results.

## Layout

| Path | Content |
|---|---|
| `forq/core.py` | IR of dynamic circuits; exact path-enumerating analyzer |
| `forq/subjects.py` | the subject programs |
| `forq/qk.py` | export to Qiskit dynamic circuits, execution on Aer |
| `forq/fuzz.py` | test cases, the input generators (Haar, Basis, BAP, RandCirc, Forq), the archive and the fuzzing loop |
| `forq/quanfuzz.py` | QuanFuzz-style baseline, re-implemented from its description (arXiv:1810.10310) |
| `forq/mutants.py` | mutation operators, branch / non-branch classification, equivalence filter |
| `forq/exact.py` | ceilings, exact reach of tests, visibility (trace distance) |
| `forq/config.py` | constants of the experiments (below) |
| `tests/` | validation of the subjects, analyzer vs. Aer, preparation circuits, smoke test |
| `scripts/scope.py` | inclusion criterion → `results/scope.json` |
| `scripts/run.py` | experiment runner (one JSON file per run, resumable) |
| `scripts/oracle.py` | sampling oracle on the archives of the runs → `results/oracle/` |
| `scripts/extras.py` | statistics of the programs outside the candidate pool → `results/extras.json` |
| `SUBJECTS.md` | source, definition, branches, ceilings and validation of every program |
| `results/` | scope, ceilings, mutants and validation results; the raw results of the runs are a separate archive (below) |

## Environment

```bash
conda env create -f environment.yml
conda activate forq
```

Versions used: Python 3.12, Qiskit 2.6.3, Qiskit Aer 0.18.4, NumPy 2.5.5,
SciPy 1.18.1.

## Raw results

The raw results (one JSON file per run, about 22 MB compressed) are in
`forq-results.tar.gz` at the repository root. Unpack it there:

```bash
tar xzf forq-results.tar.gz
```

This creates `results/main/` (ten subjects, six methods, 20 repetitions),
`results/shots/` (shots sweep), `results/surface/` (surface code),
and `results/oracle/` (sampling oracle).

## Experimental setup

- **Subjects.** A program is a main subject when the reach probability of at
  least one of its branches depends on the input (`scripts/scope.py`,
  tolerance 1e-6): ten of the fifteen candidate programs. The 17-qubit
  surface code is run separately.
- **Budget.** 5000 executions of 100 shots per run; 20 repetitions per
  subject and method. Shots sweep: 25, 50, 100, 200, 400 shots.
- **Methods.** Haar, Basis, BAP, RandCirc, Forq (`forq/fuzz.py`) and a
  QuanFuzz-style baseline (`forq/quanfuzz.py`). All share the archive rule
  and the budget and differ only in how candidates are generated.
- **Faults.** Mutants of the program (`forq/mutants.py`), at most 60 per
  subject, sampled with a fixed seed; equivalent mutants are removed by an
  exact comparison. A test kills a mutant when, in one of the Z, X, Y bases
  of the output qubits, the exact total variation distance between the
  output distributions of program and mutant is at least 0.1.
- **Sampling oracle** (`scripts/oracle.py`). For every test of a suite and
  each of the three bases, n shots of the reference and n of the program
  under test (n = 100 or 1000); statistic: the largest total variation
  distance between the two empirical distributions over tests and bases;
  permutation test with 199 re-partitions, fault reported if p <= 0.05.
- **Simulators.** All fuzzing executions run on Qiskit Aer and use only the
  classical records of the shots. The exact analyzer (`forq/core.py`) is
  used for ceilings, the exact reach of archived tests, kills, the
  equivalence filter and the distributions the sampling oracle draws from;
  `tests/` validates it against Aer.
- **Seeds.** Derived from the base seed 20270315, the subject, the method,
  the shot count and the repetition index.

## Reproducing

All commands are run from the repository root with the environment active.

**1. Smoke test (about 20 seconds).**

```bash
make smoke
```

Runs one repetition of every method on `bitflip3`. With the raw results
unpacked, each run is compared with the stored one and must be identical.

**2. Everything from scratch (about a day on a 24-thread machine with 15 GB of memory).**

```bash
make check
```

```bash
make scope
```

```bash
make experiments
```

```bash
make extras
```

```bash
make oracle
```

`make check` validates the subjects against their specifications and the
analyzer against Aer. The experiment targets use all cores but two (one Aer
thread per process) and are resumable: each run writes
`results/<experiment>/<subject>/<method>_S<shots>_r<rep>.json` and existing
files are skipped. If workers are killed for lack of memory (about 1 GB per
process on the 13-qubit subjects), lower `--procs`. Seeds are fixed, so a
rerun regenerates the same configurations (Aer sampling is seeded as well).
The sampling oracle on the 17-qubit surface code is the most expensive
single step, about three hours with 8 processes.

## Using Forq on a program

```python
from forq import subjects, fuzz, exact

prog = subjects.by_name("fivequbit")          # or build a forq.core.Program
ceil = exact.ceilings(prog)                    # lambda_b per branch
archive = fuzz.fuzz(prog, "forq", n_exec=2000, shots=100, seed=1, ceilings=ceil)
for branch, (freq, test, _) in archive.items():
    print(branch, freq, test["prep"])          # preparation circuit per branch
```

## License

MIT, see `LICENSE`.
