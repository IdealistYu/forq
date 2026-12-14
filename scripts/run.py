"""Experiment runner.  One JSON per (subject, method, shots, repetition) under
results/<exp>/<subject>/ ; finished configurations are skipped (resumable).

  python scripts/run.py main  [--procs P] [--subjects a,b] [--reps R]
  python scripts/run.py shots
"""
import argparse
import json
import os
import pickle
import sys
import time
import zlib
from multiprocessing import Pool

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)

import forq  # noqa: F401,E402  (sets thread env before numpy)
import numpy as np  # noqa: E402

from forq import config, exact, fuzz, mutants, quanfuzz, subjects  # noqa: E402
from forq.fuzz import bkey  # noqa: E402


def load_mutants(prog):
    path = f"results/mutants/{prog.name}.pkl"
    if not os.path.exists(path):
        os.makedirs("results/mutants", exist_ok=True)
        ms, infos, stats = mutants.build(prog, cap=config.MUTANT_CAP, seed=config.MUTANT_SEED)
        pickle.dump((ms, infos, stats), open(path + ".tmp", "wb"))
        os.replace(path + ".tmp", path)
        json.dump({"stats": stats, "mutants": infos},
                  open(f"results/mutants/{prog.name}.json", "w"), indent=1)
    return pickle.load(open(path, "rb"))


def versions():
    import qiskit
    import qiskit_aer
    return {"qiskit": qiskit.__version__, "aer": qiskit_aer.__version__,
            "numpy": np.__version__, "protocol": config.PROTOCOL_VERSION}


def job(a):
    exp, name, method, shots, n_exec, rep = a
    out = f"results/{exp}/{name}/{method}_S{shots}_r{rep}.json"
    if os.path.exists(out):
        return out
    prog = subjects.by_name(name)
    ceil = exact.ceilings(prog, "results/ceilings")
    muts, infos, _ = load_mutants(prog)
    seed = [config.BASE_SEED, zlib.crc32(name.encode()), fuzz.METHODS.index(method), shots, rep]
    cps = [c for c in config.checkpoints(n_exec)]
    t0 = time.time()
    used = n_exec
    if method == "quanfuzz":
        snaps, used = quanfuzz.fuzz(prog, n_exec, seed, checkpoints=cps)
    else:
        snaps = fuzz.fuzz(prog, method, n_exec, shots, seed, ceil, checkpoints=cps)
    t_fuzz = time.time() - t0
    live = [b for b in prog.branches() if ceil[b] > 1e-9]
    # unique tests over all snapshots
    tests, index = [], {}
    for snap in snaps:
        for b, (f, t, i) in snap.items():
            if i not in index:
                index[i] = len(tests)
                tests.append(t)
    reach = exact.exact_reach(prog, tests)
    # distinguishability of every mutant under every test of the final suite
    final = snaps[-1]
    fcols = sorted({index[i] for (_, _, i) in final.values()})
    tv = exact.distinguishability(prog, muts, [tests[c] for c in fcols])
    cp_out = []
    for n_c, snap in zip(cps, snaps):
        ratio = {bkey(b): (reach[index[snap[b][2]]][b] / ceil[b] if b in snap else 0.0)
                 for b in live}
        cp_out.append({"n": n_c, "saturation": float(np.mean(list(ratio.values()))),
                       "ratio": ratio, "suite_size": len({i for (_, _, i) in snap.values()})})
    killed = (tv >= config.KILL_DIST).any(axis=1)
    cp_out[-1]["killed"] = [int(x) for x in np.flatnonzero(killed)]
    res = {"exp": exp, "subject": name, "method": method, "shots": shots, "n_exec": n_exec,
           "rep": rep, "seed": seed, "versions": versions(), "kill_dist": config.KILL_DIST,
           "n_mutants": len(muts), "branch_mutants": [j for j, i in enumerate(infos) if i["branch"]],
           "checkpoints": cp_out,
           "archive": {bkey(b): {"freq": f, "exec": i, "reach": reach[index[i]][b],
                                 "test": fuzz.test_to_json(t)} for b, (f, t, i) in final.items()},
           "distinguishability_final": [float(x) for x in tv.max(axis=1)],
           "executions_used": used, "time_fuzz": t_fuzz, "time_total": time.time() - t0}
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(res, open(out + ".tmp", "w"))
    os.replace(out + ".tmp", out)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("exp")
    ap.add_argument("--procs", type=int, default=os.cpu_count() - 2)
    ap.add_argument("--subjects", default=None)
    ap.add_argument("--reps", type=int, default=config.REPS)
    ap.add_argument("--n", type=int, default=config.N_EXEC)
    ap.add_argument("--out", default=None)
    args = ap.parse_args()
    names = args.subjects.split(",") if args.subjects else config.in_scope()
    exp = args.out or args.exp
    if args.exp == "main":
        cfgs = [(m, config.SHOTS) for m in fuzz.METHODS]
    elif args.exp == "quanfuzz":            # added later; stored with the main runs
        cfgs = [("quanfuzz", config.SHOTS)]
        exp = args.out or "main"
    elif args.exp == "surface":             # added later
        cfgs = [(m, config.SHOTS) for m in fuzz.METHODS]
        names = ["surface17"]
    elif args.exp == "shots":
        cfgs = [(m, s) for m in ("forq",) for s in config.SHOT_SWEEP if s != config.SHOTS]
    else:
        raise SystemExit("unknown experiment")
    for n in names:                         # warm caches serially
        p = subjects.by_name(n)
        exact.ceilings(p, "results/ceilings")
        load_mutants(p)
    jobs = [(exp, n, m, s, args.n, r) for n in names for (m, s) in cfgs for r in range(args.reps)]
    # big subjects first so the pool stays balanced
    jobs.sort(key=lambda j: -subjects.by_name(j[1]).n)
    t0 = time.time()
    with Pool(args.procs) as pool:
        for k, o in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            if k % 20 == 0 or k == len(jobs) - 1:
                print(f"[{time.time()-t0:7.0f}s] {k+1}/{len(jobs)} {o}", flush=True)
