"""Frozen experimental protocol constants."""
import json
import os

PROTOCOL_VERSION = "1.0"
BASE_SEED = 20270315
REPS = 20
N_EXEC = 5000
SHOTS = 100
SHOT_SWEEP = (25, 50, 100, 200, 400)
KILL_DIST = 0.1
MUTANT_CAP = 60
MUTANT_SEED = 2027


def checkpoints(n):
    return sorted({max(1, round(n * f)) for f in (0.025, 0.05, 0.1, 0.2, 0.4, 0.6, 0.8, 1.0)})


def in_scope():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    d = json.load(open(os.path.join(here, "results", "scope.json")))
    return [n for n, x in d["subjects"].items() if x["in_scope"]]
