"""Apply the inclusion criterion: a subject is in scope iff at least one branch
has a reach probability that depends on the input, i.e. is not identically
equal to its ceiling lambda_b over random (state, classical input) samples."""
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)
import forq  # noqa: F401,E402  (sets thread env before numpy)
import numpy as np  # noqa: E402

from forq import core, exact, subjects  # noqa: E402

rng = np.random.default_rng(1)
out = {}
for s in subjects.all_subjects():
    ceil = exact.ceilings(s, "results/ceilings")
    k = len(s.inputs)
    dev = 0.0
    haar = {b: [] for b in ceil}
    for _ in range(64 if s.vdim else 1):
        v = rng.uniform(*s.vrange, size=s.vdim)
        B = 4 if s.vdim else 64
        st = np.concatenate([core.haar_states(rng, B, k), np.eye(2 ** k, dtype=complex)[:min(2 ** k, 32)]])
        bp = core.branch_probs(s, core.run_paths(s, core.embed_inputs(s, st), v))
        for b in ceil:
            dev = max(dev, float(np.abs(bp[b] - ceil[b]).max()))
            haar[b] += list(bp[b][:B])
    st = s.stats()
    out[s.name] = {"in_scope": bool(dev > 1e-6), "max_deviation_from_ceiling": dev,
                   "family": s.family, "qubits": s.n, "inputs": k, "vdim": s.vdim,
                   "gates": st["gates"], "measurements": st["meas"], "branches": st["branches"],
                   "dead_branches": int(sum(c < 1e-9 for c in ceil.values())),
                   "ceiling_min": min(ceil.values()), "ceiling_mean": float(np.mean(list(ceil.values()))),
                   "haar_mean_reach": float(np.mean([np.mean(x) for x in haar.values()])),
                   "desc": s.desc}
    print(s.name, out[s.name]["in_scope"], f"dev={dev:.3g}", f"ceil min={out[s.name]['ceiling_min']:.3f}")
json.dump({"criterion": "exists branch b and input (psi, v) with p_b(psi, v) != lambda_b (tolerance 1e-6)",
           "subjects": out}, open("results/scope.json", "w"), indent=1)
