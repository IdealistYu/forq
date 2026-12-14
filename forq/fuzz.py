"""Test-case representation, candidate generators (Forq and baselines), the
shared archive rule, and the fuzzing loop.  All executions go through Aer."""
from __future__ import annotations

import math

import numpy as np

from . import core
from .qk import run_counts, to_qiskit

METHODS = ("haar", "basis", "bap", "randcirc", "forq", "quanfuzz")
SHOT_METHODS = METHODS[:5]          # methods that execute on Aer with shots


def bkey(b):
    return f"{b[0]}:{b[1]}"


# ------------------------------------------------------------ test cases
def make_test(v, prep=None, state=None):
    return {"v": [float(x) for x in v], "prep": prep, "state": state}


def test_state(prog, test):
    k = len(prog.inputs)
    if test["state"] is not None:
        return np.asarray(test["state"], dtype=complex)
    return core.prep_state(k, test["prep"])


def test_to_json(test):
    out = {"v": test["v"]}
    if test["state"] is not None:
        s = np.asarray(test["state"])
        out["state"] = [[float(z.real), float(z.imag)] for z in s]
    else:
        out["prep"] = [[n, [int(q) for q in qs], list(ps)] for n, qs, ps in test["prep"]]
    return out


def test_from_json(d):
    if "state" in d:
        return make_test(d["v"], state=np.array([complex(a, b) for a, b in d["state"]]))
    return make_test(d["v"], prep=[(n, tuple(qs), tuple(ps)) for n, qs, ps in d["prep"]])


# ------------------------------------------------------------ generators
def rand_v(prog, rng):
    lo, hi = prog.vrange
    return list(rng.uniform(lo, hi, size=prog.vdim))


CLIFFORD_ANGLES = (math.pi / 2, -math.pi / 2, math.pi)
SMALL = 0.4            # std of small rotation angles / angle perturbations


def rand_angle(rng):
    r = rng.random()
    if r < 0.5:
        return float(CLIFFORD_ANGLES[rng.integers(3)])
    if r < 0.75:
        return float(rng.normal(0, SMALL))
    return float(rng.uniform(-math.pi, math.pi))


def rand_gate(rng, k):
    """A random Pauli rotation exp(-i theta/2 P): the weight of P is
    geometric (1 w.p. 1/2, 2 w.p. 1/4, ...), capped at k."""
    w = 1
    while w < k and rng.random() < 0.5:
        w += 1
    qs = tuple(sorted(int(q) for q in rng.choice(k, w, replace=False)))
    letters = "".join("xyz"[i] for i in rng.integers(0, 3, size=w))
    return ("pr", qs, (rand_angle(rng), letters))


def rand_circuit(rng, k):
    return [rand_gate(rng, k) for _ in range(int(rng.integers(0, 3 * k + 1)))]


def gen_haar(prog, rng):
    k = len(prog.inputs)
    return make_test(rand_v(prog, rng), state=core.haar_states(rng, 1, k)[0])


def gen_basis(prog, rng):
    k = len(prog.inputs)
    bits = rng.integers(0, 2, size=k)
    return make_test(rand_v(prog, rng), prep=[("x", (q,), ()) for q in range(k) if bits[q]])


BAP_EPS_MAX = math.pi / 4


def gen_bap(prog, rng):
    """Basis-anchored perturbation: a random computational basis state followed
    by small single-qubit rotations (exploration strategy of Quest)."""
    k = len(prog.inputs)
    bits = rng.integers(0, 2, size=k)
    eps = rng.uniform(0, BAP_EPS_MAX)
    prep = [("x", (q,), ()) for q in range(k) if bits[q]]
    for q in range(k):
        prep.append(("ry", (q,), (float(rng.uniform(-eps, eps)),)))
        prep.append(("rz", (q,), (float(rng.uniform(-eps, eps)),)))
    return make_test(rand_v(prog, rng), prep=prep)


def gen_randcirc(prog, rng):
    return make_test(rand_v(prog, rng), prep=rand_circuit(rng, len(prog.inputs)))


# ------------------------------------------------------------ mutation
MAXLEN_FACTOR = 8


def mutate(prog, test, rng, pool):
    """Apply 1-3 random mutation operators to a (v, circuit) test case."""
    k = len(prog.inputs)
    prep = list(test["prep"])
    v = list(test["v"])
    maxlen = MAXLEN_FACTOR * k
    nmut = 1 + int(rng.random() < 0.5) + int(rng.random() < 0.25)
    for _ in range(nmut):
        if prog.vdim and rng.random() < 0.5:
            lo, hi = prog.vrange
            i = int(rng.integers(prog.vdim))
            if rng.random() < 0.8:
                v[i] = float(np.clip(v[i] + rng.normal(0, 0.05 * (hi - lo)), lo, hi))
            else:
                v[i] = float(rng.uniform(lo, hi))
            continue
        r = rng.random()
        if r < 0.40 or not prep:                       # insert a rotation
            if len(prep) < maxlen:
                pos = len(prep) if rng.random() < 0.5 else int(rng.integers(len(prep) + 1))
                prep.insert(pos, rand_gate(rng, k))
        elif r < 0.55:                                 # delete a rotation
            prep.pop(int(rng.integers(len(prep))))
        elif r < 0.75:                                 # perturb an angle
            i = int(rng.integers(len(prep)))
            n, qs, (th, letters) = prep[i]
            prep[i] = (n, qs, (float(th + rng.normal(0, SMALL)), letters))
        elif r < 0.90:                                 # change the Pauli string
            i = int(rng.integers(len(prep)))
            new = rand_gate(rng, k)
            prep[i] = (new[0], new[1], (prep[i][2][0], new[2][1]))
        else:                                          # splice with another test
            other = pool[int(rng.integers(len(pool)))]["prep"] if pool else []
            cut = int(rng.integers(len(prep) + 1))
            cut2 = int(rng.integers(len(other) + 1))
            prep = (prep[:cut] + list(other[cut2:]))[:maxlen]
    return make_test(v, prep=prep)


# ------------------------------------------------------------ execution
def execute(prog, test, shots, seed):
    """Run one test on Aer; return observed reach frequency of every branch."""
    qc = to_qiskit(prog, test["v"], prep=test["prep"], in_state=test["state"])
    counts = run_counts([qc], shots, seed=seed)[0]
    freq = {}
    for rec, c in counts.items():
        for b in prog.branches_of(rec):
            freq[b] = freq.get(b, 0) + c
    return {b: c / shots for b, c in freq.items()}


# ------------------------------------------------------------ fuzz loop
N_INIT = 10
SAT_TOL = 0.02


def fuzz(prog, method, n_exec, shots, seed, ceilings=None, checkpoints=None):
    """Run `n_exec` executions of `shots` shots each.  Every method uses the
    same archive rule: per branch, keep the test with the highest observed
    reach frequency (a tie replaces the incumbent).  Returns (archive, log) where archive maps branch ->
    (freq, test, exec_index).  With `checkpoints` (sorted execution counts)
    a list of archive snapshots is returned instead."""
    rng = np.random.default_rng(seed)
    blist = prog.branches()
    archive = {}
    snaps = []
    gen = {"haar": gen_haar, "basis": gen_basis, "bap": gen_bap,
           "randcirc": gen_randcirc}.get(method)
    for i in range(n_exec):
        if method == "forq" and i >= N_INIT and archive:
            gaps = np.array([max(ceilings[b] - archive[b][0], 0.0) if b in archive
                             else ceilings[b] for b in blist])
            gaps[gaps < SAT_TOL] = 0.0
            cand_b = [b for b in blist if b in archive]
            if gaps.sum() > 0:
                # pick an unsaturated branch (weight = remaining gap); mutate
                # its archived test, or the test of a random branch if none yet
                tb = blist[int(rng.choice(len(blist), p=gaps / gaps.sum()))]
                if tb not in archive:
                    tb = cand_b[int(rng.integers(len(cand_b)))]
            else:
                tb = cand_b[int(rng.integers(len(cand_b)))]
            pool = [archive[b][1] for b in cand_b]
            # the parent is the target's own archived test, or (half of the
            # time) any archived test, so saturated tests can seed neighbours
            parent = archive[tb][1] if rng.random() < 0.5 else pool[int(rng.integers(len(pool)))]
            test = mutate(prog, parent, rng, pool)
        elif method == "forq":
            test = gen_randcirc(prog, rng)
        else:
            test = gen(prog, rng)
        freq = execute(prog, test, shots, int(rng.integers(2 ** 31)))
        for b, f in freq.items():
            if b not in archive or f >= archive[b][0]:     # ties replace
                archive[b] = (f, test, i)
        if checkpoints and (i + 1) in checkpoints:
            snaps.append(dict(archive))
    return snaps if checkpoints else archive
