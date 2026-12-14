"""Smoke test (about a minute): one repetition of every method on bitflip3,
written to results/smoke/.  If the stored raw results are present
(results/main/), each run is compared with the stored one: same seed, so the
archive, the checkpoints and the visibilities must be identical."""
import glob
import json
import os
import subprocess
import sys

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(root)
subprocess.check_call([sys.executable, "scripts/run.py", "main", "--subjects", "bitflip3", "--reps", "1",
                       "--procs", "5", "--out", "smoke"])
bad = 0
for f in sorted(glob.glob("results/smoke/bitflip3/*.json")):
    d = json.load(open(f))
    line = f"{d['method']:9s} saturation {d['checkpoints'][-1]['saturation']:.3f}"
    ref = f.replace("results/smoke", "results/main")
    if os.path.exists(ref):
        r = json.load(open(ref))
        same = all(d[k] == r[k] for k in ("archive", "checkpoints", "distinguishability_final"))
        bad += not same
        line += "   identical to the stored run" if same else "   DIFFERS from the stored run"
    else:
        line += "   (no stored run to compare with)"
    print(line)
sys.exit(1 if bad else 0)
