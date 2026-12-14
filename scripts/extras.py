"""Static facts about the subjects outside the candidate pool: size, ceilings and the mean reach of Haar-random inputs.
Writes results/extras.json, the statistics shown in SUBJECTS.md."""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from forq import core, exact, subjects  # noqa: E402

GROUPS = {"larger": ["surface17"], "frac": ["usd", "qpeising2", "qpeising3"]}


def haar_mean_reach(prog):
    """Mean over branches of the expected reach of a Haar-random input.
    Small programs: exactly, as tr(E_b) / 2^k.  Larger ones: on 8 Haar
    states (their branches are the cases of complete switches, so the mean
    over branches is the same for every input)."""
    k = len(prog.inputs)
    if prog.n <= core.COMPACT_ABOVE:
        return float(np.mean([np.trace(E).real / 2 ** k for E in exact.effects(prog).values()]))
    rng = np.random.default_rng(0)
    paths = core.run_paths(prog, core.embed_inputs(prog, core.haar_states(rng, 8, k)))
    rp = core.record_probs(paths)
    p = {b: 0.0 for b in prog.branches()}
    for rec, v in rp.items():
        for b in prog.branches_of(rec):
            p[b] = p[b] + v
    return float(np.mean([np.mean(v) for v in p.values()]))


if __name__ == "__main__":
    out = {}
    for group, names in GROUPS.items():
        for name in names:
            prog = subjects.by_name(name)
            cl = list(exact.ceilings(prog, "results/ceilings").values())
            st = prog.stats()
            out[name] = {"group": group, "qubits": prog.n, "inputs": len(prog.inputs), "gates": st["gates"],
                         "measurements": st["meas"], "branches": st["branches"],
                         "ceiling_min": float(min(cl)), "ceiling_max": float(max(cl)),
                         "ceiling_mean": float(np.mean(cl)), "haar_mean_reach": haar_mean_reach(prog),
                         "desc": prog.desc}
            print(name, out[name], flush=True)
    json.dump(out, open("results/extras.json", "w"), indent=1)
