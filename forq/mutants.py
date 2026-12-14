"""Mutation operators on the IR, mutant classification (branch / non-branch)
and exact filtering of equivalent mutants."""
from __future__ import annotations

import copy
import dataclasses

import numpy as np

from . import core

REPLACE = {"x": ["y", "z"], "y": ["x", "z"], "z": ["x", "y"],
           "s": ["sdg"], "sdg": ["s"], "t": ["tdg"], "tdg": ["t"],
           "cx": ["cz"], "cz": ["cx"]}
PARAM = ("rx", "ry", "rz", "p", "cp", "crz")


def _sites(ops, path=(), inb=False):
    """Yield (path, op, in_branch) for every op, depth first.  A path is a
    tuple of keys navigating nested lists/dicts."""
    for i, op in enumerate(ops):
        yield path + (i,), op, inb
        if op[0] == "if":
            yield from _sites(op[2], path + (i, 2), True)
            yield from _sites(op[3], path + (i, 3), True)
        elif op[0] == "sw":
            for val in sorted(op[2]):
                yield from _sites(op[2][val], path + (i, 2, val), True)
            if op[3]:
                yield from _sites(op[3], path + (i, 3), True)


def _get(ops, path):
    x = ops
    for kx in path:
        x = x[kx]
    return x


def _set(ops, path, new):
    """Replace (or delete when new is None) the op at `path` in a deep copy."""
    ops = _thaw(copy.deepcopy(ops))
    parent = _get(ops, path[:-1])
    if new is None:
        del parent[path[-1]]
    else:
        parent[path[-1]] = new
    return ops


def _thaw(ops):
    """Make nested op tuples mutable lists (bodies stay lists)."""
    out = []
    for op in ops:
        if op[0] == "if":
            out.append(["if", op[1], _thaw(op[2]), _thaw(op[3])])
        elif op[0] == "sw":
            out.append(["sw", op[1], {k: _thaw(b) for k, b in op[2].items()},
                        _thaw(op[3]) if op[3] else op[3]])
        else:
            out.append(op)
    return out


def _neg(p):
    if isinstance(p, tuple):
        return ("v", p[1], -p[2], -p[3])
    return -p


def generate(prog):
    """All first-order mutants: list of (Program, info dict)."""
    out = []

    def add(ops, kind, inb, where):
        mp = dataclasses.replace(prog, ops=ops, name=prog.name)
        out.append((mp, {"op": kind, "branch": bool(inb), "site": where}))

    sites = list(_sites(prog.ops))
    for path, op, inb in sites:
        where = ".".join(map(str, path))
        if op[0] == "g":
            _, name, qs, ps = op
            for new in REPLACE.get(name, []):
                add(_set(prog.ops, path, ("g", new, qs, ps)), "gate-replace", inb, where)
            add(_set(prog.ops, path, None), "gate-delete", inb, where)
            for j, q in enumerate(qs):
                for q2 in (q - 1, q + 1):
                    if 0 <= q2 < prog.n and q2 not in qs:
                        nq = list(qs)
                        nq[j] = q2
                        add(_set(prog.ops, path, ("g", name, nq, ps)), "wrong-qubit", inb, where)
            if name in ("cx", "ccx"):
                nq = list(qs)
                nq[0], nq[-1] = nq[-1], nq[0]
                add(_set(prog.ops, path, ("g", name, nq, ps)), "ctrl-target-swap", inb, where)
            if name in PARAM:
                add(_set(prog.ops, path, ("g", name, qs, tuple(_neg(p) for p in ps))),
                    "angle-negate", inb, where)
        elif op[0] == "if":
            c, val = op[1]
            add(_set(prog.ops, path, ("if", (c, 1 - val), op[2], op[3])), "cond-negate", True, where)
        elif op[0] == "sw":
            vals = sorted(op[2])
            for a in range(len(vals)):
                for b in range(a + 1, len(vals)):
                    cases = dict(op[2])
                    cases[vals[a]], cases[vals[b]] = cases[vals[b]], cases[vals[a]]
                    add(_set(prog.ops, path, ("sw", op[1], cases, op[3])), "case-swap", True,
                        f"{where}:{vals[a]}<->{vals[b]}")
    meas = [(path, op, inb) for path, op, inb in sites if op[0] == "m"]
    for (p1, m1, i1), (p2, m2, i2) in zip(meas, meas[1:]):
        ops = _set(prog.ops, p1, ("m", m1[1], m2[2]))
        ops = _set(ops, p2, ("m", m2[1], m1[2]))
        add(ops, "clbit-swap", i1 or i2, ".".join(map(str, p1)))
    return out


def reference(prog, rng, n_inputs=8):
    """Inputs for the equivalence check and the original program's reduced
    output states on them: Haar states (and random classical inputs).
    For programs in compact form (more than core.COMPACT_ABOVE qubits) the
    reduced states are too large to keep; the path states are stored instead,
    one input per entry, and compared record by record in `is_equivalent`."""
    k = len(prog.inputs)
    big = prog.n > core.COMPACT_ABOVE
    reps = 1 if prog.vdim == 0 else n_inputs
    B = n_inputs if prog.vdim == 0 else 1
    ref = []
    for _ in range(reps):
        states = core.haar_states(rng, B, k)
        v = rng.uniform(*prog.vrange, size=prog.vdim)
        if big:
            for i in range(B):
                psi = core.embed_inputs(prog, states[i:i + 1])
                ref.append((psi, v, ("paths", prog, core.run_paths(prog, psi, v))))
        else:
            psi = core.embed_inputs(prog, states)
            ref.append((psi, v, core.reduced_states(prog, core.run_paths(prog, psi, v))))
    return ref


def _by_record(paths):
    out = {}
    for rec, st in paths:
        out.setdefault(rec, []).append((rec, st))
    return out


def is_equivalent(ref, mut, tol=1e-9):
    """Exact equivalence check: identical unnormalised reduced output state for
    every classical record, on every reference input."""
    for psi, v, a in ref:
        if isinstance(a, tuple):                       # compact form: one record at a time
            pa, pb = _by_record(a[2]), _by_record(core.run_paths(mut, psi, v))
            for rec in set(pa) | set(pb):
                x = core.reduced_states(a[1], pa[rec])[rec] if rec in pa else 0.0
                y = core.reduced_states(mut, pb[rec])[rec] if rec in pb else 0.0
                if np.abs(x - y).max() > tol:
                    return False
            continue
        b = core.reduced_states(mut, core.run_paths(mut, psi, v))
        for rec in set(a) | set(b):
            if rec not in a or rec not in b:
                x = a.get(rec, b.get(rec))
                if np.abs(x).max() > tol:
                    return False
            elif np.abs(a[rec] - b[rec]).max() > tol:
                return False
    return True


def build(prog, cap=60, seed=2027):
    """Non-equivalent mutants, at most `cap` per class (branch / non-branch).
    The candidates of a class are shuffled with a fixed seed and examined in
    that order, discarding equivalent ones, until `cap` are kept (i.e. a
    uniform sample of the non-equivalent mutants of the class).
    Returns (mutants, infos, stats)."""
    rng = np.random.default_rng(seed)
    allm = generate(prog)
    ref = reference(prog, rng)
    stats = {"generated": len(allm), "examined": 0, "equivalent": 0}
    sel = []
    for cls in (True, False):
        idx = [j for j, (_, i) in enumerate(allm) if i["branch"] == cls]
        stats["generated_branch" if cls else "generated_other"] = len(idx)
        kept = 0
        for j in rng.permutation(idx):
            if kept == cap:
                break
            stats["examined"] += 1
            if is_equivalent(ref, allm[j][0]):
                stats["equivalent"] += 1
            else:
                sel.append(int(j))
                kept += 1
    sel.sort()
    return [allm[j][0] for j in sel], [allm[j][1] for j in sel], stats
