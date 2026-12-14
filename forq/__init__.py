"""Forq: reach-probability-guided fuzzing of dynamic quantum circuits."""
import os

# one thread per process: parallelism comes from multiprocessing
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
