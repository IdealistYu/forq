"""Exact (analyzer-side) quantities: ceilings, reach of tests, kills."""
from __future__ import annotations

import json
import os

import numpy as np
from scipy.optimize import minimize_scalar

from . import core
from .fuzz import bkey, test_state

BASES = ("Z", "X", "Y")


def effects(prog, v=()):
    k = len(prog.inputs)
    basis = np.eye(2 ** k, dtype=complex)
    paths = core.run_paths(prog, core.embed_inputs(prog, basis), v)
    blist = prog.branches()
    E = {b: np.zeros((2 ** k, 2 ** k), dtype=complex) for b in blist}
    for rec, st in paths:
        F = st.reshape(2 ** k, -1)
        G = F.conj() @ F.T
        for b in prog.branches_of(rec):
            E[b] += G
    return E


def ceilings(prog, cache_dir=None):
    """lambda_b for every branch.  With classical inputs (vdim == 1) the
    ceiling is the maximum over v: dense grid followed by bounded refinement."""
    path = os.path.join(cache_dir, prog.name + ".json") if cache_dir else None
    blist = prog.branches()
    if path and os.path.exists(path):
        d = json.load(open(path))
        return {b: d[bkey(b)] for b in blist}
    if prog.vdim == 0:
        out = core.branch_ceilings(prog)
    else:
        assert prog.vdim == 1
        lo, hi = prog.vrange
        grid = np.linspace(lo, hi, 257)
        vals = [core.branch_ceilings(prog, [x]) for x in grid]
        out = {}
        for b in blist:
            ys = np.array([c[b] for c in vals])
            i = int(ys.argmax())
            a, c = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
            r = minimize_scalar(lambda x: -core.branch_ceilings(prog, [x])[b],
                                bounds=(a, c), method="bounded",
                                options={"xatol": 1e-10})
            out[b] = max(float(ys[i]), float(-r.fun))
    out = {b: min(1.0, max(0.0, float(x))) for b, x in out.items()}
    if path:
        os.makedirs(cache_dir, exist_ok=True)
        json.dump({bkey(b): x for b, x in out.items()}, open(path, "w"), indent=1)
    return out


def _groups(tests, prog=None):
    """Indices of tests sharing a classical input, in chunks small enough that
    one batch of all path states stays within a few tens of MB."""
    g = {}
    for i, t in enumerate(tests):
        g.setdefault(tuple(t["v"]), []).append(i)
    if prog is None:
        return list(g.items())
    size = int(min(64, max(1, 2 ** 22 // (2 ** prog.n * 2 ** prog.nclbits))))
    return [(v, idx[lo:lo + size]) for v, idx in g.items() for lo in range(0, len(idx), size)]


def exact_reach(prog, tests):
    """List (one per test) of dict branch -> exact reach probability."""
    out = [None] * len(tests)
    blist = prog.branches()
    for v, idx in _groups(tests, prog):
        states = np.stack([test_state(prog, tests[i]) for i in idx])
        paths = core.run_paths(prog, core.embed_inputs(prog, states), v)
        bp = core.branch_probs(prog, paths, blist)
        for j, i in enumerate(idx):
            out[i] = {b: float(bp[b][j]) for b in blist}
    return out


def max_tv(prog, mutants, tests):
    """(n_mutants, n_tests) array: max over Z/X/Y output bases of the exact TV
    distance between the joint (record, output) distributions of the original
    program and the mutant."""
    res = np.zeros((len(mutants), len(tests)))
    for v, idx in _groups(tests, prog):
        states = np.stack([test_state(prog, tests[i]) for i in idx])
        st = core.embed_inputs(prog, states)
        ref_paths = core.run_paths(prog, st, v)
        ref = {bs: core.output_dists(prog, ref_paths, bs) for bs in BASES}
        for mi, mut in enumerate(mutants):
            paths = core.run_paths(mut, st, v)
            tv = np.zeros(len(idx))
            for bs in BASES:
                tv = np.maximum(tv, core.tv_distance(ref[bs], core.output_dists(mut, paths, bs)))
            res[mi, idx] = tv
    return res


def distinguishability(prog, mutants, tests):
    """(n_mutants, n_tests) array of trace distances between the output
    (classical record + state of the output qubits) of the original program
    and of each mutant."""
    res = np.zeros((len(mutants), len(tests)))
    for v, idx in _groups(tests, prog):
        states = np.stack([test_state(prog, tests[i]) for i in idx])
        st = core.embed_inputs(prog, states)
        ref_paths = core.run_paths(prog, st, v)
        for mi, mut in enumerate(mutants):
            res[mi, idx] = core.trace_distance(prog, ref_paths, core.run_paths(mut, st, v))
    return res
