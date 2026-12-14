"""Finite-shot differential oracle on the final suites of the main experiment.  One JSON per main run under results/oracle/.

  python scripts/oracle.py [--procs P] [--subjects a,b]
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
import forq  # noqa: F401,E402
import numpy as np  # noqa: E402

from forq import config, core, exact, fuzz, subjects  # noqa: E402

SETTINGS = ("Z", "X", "Y")
NS = (100, 1000)
SRC = "main"
OUTDIR = "results/oracle"
NPERM = 199
ALPHA = 0.05


def flat(prog, paths, basis):
    """(B, n_records * 2**k_out) outcome probabilities, records in sorted order
    of all 2**nclbits values (missing records are zero)."""
    d = core.output_dists(prog, paths, basis)
    some = next(iter(d.values()))
    out = np.zeros((some.shape[0], 2 ** prog.nclbits, some.shape[1]))
    for rec, p in d.items():
        out[:, rec, :] = p
    return out.reshape(some.shape[0], -1)


def sample(rng, p, n):
    """n shots from p, kept sparse: (indices of the outcomes that occurred, counts).
    A dense count vector has 2**17 entries on the 17-qubit subjects."""
    p = np.clip(p, 0, None)
    c = rng.multinomial(n, p / p.sum())
    nz = np.flatnonzero(c)
    return nz, c[nz]


def partitions(rng, n_strata, n):
    """Per stratum, NPERM random choices of n of the 2n pooled shots."""
    return [np.argsort(rng.random((NPERM, 2 * n)), axis=1)[:, :n].astype(np.int16) for _ in range(n_strata)]


def decide(A, Bc, n, P):
    """A, Bc: lists (one per stratum) of count vectors with n shots each.
    Permutation test of max_strata TV(A_s, B_s); P from `partitions`."""
    obs = 0.0
    null = np.zeros(NPERM)
    rows = np.arange(NPERM)[:, None]
    for (ia, ca), (ib, cb), perm in zip(A, Bc, P):
        nz = np.union1d(ia, ib)                        # sorted, as flatnonzero of the dense sum
        a = np.zeros(len(nz), dtype=np.int64); a[np.searchsorted(nz, ia)] = ca
        b = np.zeros(len(nz), dtype=np.int64); b[np.searchsorted(nz, ib)] = cb
        obs = max(obs, 0.5 * np.abs(a - b).sum() / n)
        K = len(nz)
        if K == 1:
            continue                                   # a single outcome: TV is 0 under every permutation
        lab = np.concatenate([np.repeat(np.arange(K), a), np.repeat(np.arange(K), b)])
        cnt = np.bincount((lab[perm] + rows * K).ravel(), minlength=NPERM * K).reshape(NPERM, K)
        null = np.maximum(null, 0.5 * np.abs(2 * cnt - (a + b)).sum(axis=1) / n)
    p = (1 + int((null >= obs - 1e-12).sum())) / (NPERM + 1)
    return p <= ALPHA, obs


def job(a):
    name, method, rep = a
    out = f"{OUTDIR}/{name}/{method}_S{config.SHOTS}_r{rep}.json"
    if os.path.exists(out):
        return out
    t0 = time.time()
    prog = subjects.by_name(name)
    muts, infos, _ = pickle.load(open(f"results/mutants/{name}.pkl", "rb"))
    d = json.load(open(f"results/{SRC}/{name}/{method}_S{config.SHOTS}_r{rep}.json"))
    tests, seen = [], set()
    for e in d["archive"].values():
        if e["exec"] not in seen:
            seen.add(e["exec"]); tests.append(fuzz.test_from_json(e["test"]))
    rng = np.random.default_rng([config.BASE_SEED, zlib.crc32(name.encode()), fuzz.METHODS.index(method), 9001, rep])
    T = len(tests)
    # exact outcome distributions of the reference: ref[s][t]
    groups = [(v, idx, core.embed_inputs(prog, np.stack([fuzz.test_state(prog, tests[i]) for i in idx]), compact=True))
              for v, idx in exact._groups(tests, prog)]
    ref = {s: [None] * T for s in SETTINGS}
    for v, idx, st in groups:
        paths = core.run_paths(prog, st, v)
        for s in SETTINGS:
            f = flat(prog, paths, s)
            for j, i in enumerate(idx):
                ref[s][i] = f[j]
        del paths

    def mutant_dists(mut):
        """Outcome distributions of one mutant (float32, as stored before
        sampling); computed on demand so that only one mutant is in memory."""
        mp = {s: [None] * T for s in SETTINGS}
        for v, idx, st in groups:
            paths = core.run_paths(mut, st, v)
            for s in SETTINGS:
                f = flat(mut, paths, s).astype(np.float32)
                for j, i in enumerate(idx):
                    mp[s][i] = f[j]
            del paths
        return mp

    strata = [(s, i) for s in SETTINGS for i in range(T)]
    tv_exact = []
    res = {"detected": {}, "false_alarm": {}, "stat": {}}
    for k, n in enumerate(NS):                         # same order of random draws as with all mutants in memory
        A = [sample(rng, ref[s][i], n) for s, i in strata]           # reference sample, shared
        A2 = [sample(rng, ref[s][i], n) for s, i in strata]
        P = partitions(rng, len(strata), n)
        res["false_alarm"][str(n)] = bool(decide(A, A2, n, P)[0])
        det, stat = [], []
        for mut in muts:
            mp = mutant_dists(mut)
            if k == 0:
                tv_exact.append(max(0.5 * float(np.abs(ref[s][i] - mp[s][i]).sum()) for s, i in strata))
            Bc = [sample(rng, mp[s][i].astype(np.float64), n) for s, i in strata]
            del mp
            ok, obs = decide(A, Bc, n, P)
            det.append(int(ok)); stat.append(float(obs))
        res["detected"][str(n)] = det
        res["stat"][str(n)] = stat
    o = {"exp": "oracle", "subject": name, "method": method, "rep": rep, "n_tests": T,
         "settings": list(SETTINGS), "shots": list(NS), "nperm": NPERM, "alpha": ALPHA,
         "branch_mutants": d["branch_mutants"], "n_mutants": len(muts),
         "tv_exact_zxy": tv_exact, **res, "time": time.time() - t0}
    os.makedirs(os.path.dirname(out), exist_ok=True)
    json.dump(o, open(out + ".tmp", "w"))
    os.replace(out + ".tmp", out)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--procs", type=int, default=10)
    ap.add_argument("--subjects", default=None)
    ap.add_argument("--src", default="main")
    ap.add_argument("--out", default="results/oracle")
    ap.add_argument("--reps", type=int, default=config.REPS)
    args = ap.parse_args()
    names = args.subjects.split(",") if args.subjects else config.in_scope()
    SRC = args.src
    OUTDIR = args.out
    jobs = [(n, m, r) for n in names for m in fuzz.METHODS for r in range(args.reps)]
    jobs.sort(key=lambda j: -subjects.by_name(j[0]).n)
    t0 = time.time()
    with Pool(args.procs) as pool:
        for k, o in enumerate(pool.imap_unordered(job, jobs, chunksize=1)):
            if k % 20 == 0 or k == len(jobs) - 1:
                print(f"[{time.time()-t0:7.0f}s] {k+1}/{len(jobs)} {o}", flush=True)
