"""A QuanFuzz-style baseline (Wang et al., arXiv:1810.10310), re-implemented
from its description for dynamic circuits.

What is kept from QuanFuzz:
  * the input is the state of the input register, starting from |0..0>;
  * a candidate is derived from a kept input by visiting every qubit and
    applying two gates drawn from {H, X, S, Y, T, Z} to it;
  * the fitness of a candidate for a branch is the exact probability weight
    of the measurement values that trigger the branch, read from the
    simulator state (no shots);
  * per branch, the six candidates of highest weight are kept, and the search
    for a branch stops once the best weight exceeds a threshold (0.5).

What we add so that it fits the common protocol: the branches are served
round-robin (one iteration each, branches above the threshold are skipped),
every evaluated candidate counts as one execution of the budget, and every
candidate updates the common archive (per branch, the test of highest
weight).  A classical input is drawn at random for a seed and, for half of
the candidates, perturbed as in Forq.
"""
from __future__ import annotations

import numpy as np

from . import exact
from .fuzz import make_test, rand_v, test_state

GATES = ("h", "x", "s", "y", "t", "z")
BEAM = 6
THRESHOLD = 0.5


def _derive(prog, test, rng):
    k = len(prog.inputs)
    prep = list(test["prep"])
    for q in range(k):
        for _ in range(2):
            prep.append((GATES[int(rng.integers(len(GATES)))], (q,), ()))
    v = list(test["v"])
    if prog.vdim and rng.random() < 0.5:
        lo, hi = prog.vrange
        i = int(rng.integers(prog.vdim))
        if rng.random() < 0.8:
            v[i] = float(np.clip(v[i] + rng.normal(0, 0.05 * (hi - lo)), lo, hi))
        else:
            v[i] = float(rng.uniform(lo, hi))
    return make_test(v, prep=prep)


def fuzz(prog, n_exec, seed, checkpoints=None):
    rng = np.random.default_rng(seed)
    blist = prog.branches()
    E0 = exact.effects(prog) if prog.vdim == 0 else None
    state = {"n": 0}
    archive, snaps = {}, []

    def weigh(test):
        """Exact reach probability of every branch; one execution."""
        E = E0 if E0 is not None else exact.effects(prog, test["v"])
        psi = test_state(prog, test)
        w = {b: float(np.real(np.vdot(psi, E[b] @ psi))) for b in blist}
        i = state["n"]
        for b, f in w.items():
            if f > 0 and (b not in archive or f >= archive[b][0]):
                archive[b] = (f, test, i)
        state["n"] += 1
        if checkpoints and state["n"] in checkpoints:
            snaps.append(dict(archive))
        return w

    seed_test = make_test(rand_v(prog, rng), prep=[])
    w0 = weigh(seed_test)
    beams = {b: [(w0[b], seed_test)] for b in blist}
    while state["n"] < n_exec:
        todo = [b for b in blist if beams[b][0][0] <= THRESHOLD]
        if not todo:
            break                      # every branch is above the threshold
        for b in todo:
            new = []
            for _, t in beams[b]:
                if state["n"] >= n_exec:
                    break
                c = _derive(prog, t, rng)
                new.append((weigh(c)[b], c))
            beams[b] = sorted(beams[b] + new, key=lambda x: -x[0])[:BEAM]
            if state["n"] >= n_exec:
                break
    used = state["n"]
    if checkpoints:
        while len(snaps) < len(checkpoints):      # stopped early: suite is final
            snaps.append(dict(archive))
        return snaps, used
    return archive, used
