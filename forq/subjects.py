"""Subject programs: dynamic quantum circuits with measurement-controlled
branches, taken from the standard repertoire (teleportation-style gadgets,
measurement-based uncomputation, QEC decoders, adaptive phase estimation,
semiclassical QFT, repeat-until-success)."""
from __future__ import annotations

import itertools
import math

from .core import Program


def g(name, *qubits, p=()):
    return ("g", name, list(qubits), tuple(p))


def m(q, c):
    return ("m", q, c)


def iff(c, val, body, orelse=None):
    return ("if", (c, val), body, orelse or [])


def sw(reg, cases, default=None):
    return ("sw", reg, cases, default)


# ------------------------------------------------------- teleportation family
def teleport():
    ops = [g("h", 1), g("cx", 1, 2), g("cx", 0, 1), g("h", 0),
           m(0, 0), m(1, 1),
           iff(1, 1, [g("x", 2)]), iff(0, 1, [g("z", 2)])]
    return Program("teleport", 3, [0], [2], {"mz": [0], "mx": [1]}, ops,
                   desc="Quantum teleportation", family="gadget")


def tgate():
    ops = [g("h", 1), g("t", 1), g("cx", 0, 1), m(1, 0), iff(0, 1, [g("s", 0)])]
    return Program("tgate", 2, [0], [0], {"c": [0]}, ops,
                   desc="T gate by magic-state injection", family="gadget")


def lrcnot():
    # control 0, Bell pair (1,2), target 3
    ops = [g("h", 1), g("cx", 1, 2), g("cx", 0, 1), g("cx", 2, 3),
           m(1, 0), g("h", 2), m(2, 1),
           iff(0, 1, [g("x", 3)]), iff(1, 1, [g("z", 0)])]
    return Program("lrcnot", 4, [0, 3], [0, 3], {"a": [0], "b": [1]}, ops,
                   desc="Long-range CNOT via gate teleportation", family="gadget")


def anduncompute():
    # a=0, b=1, t=2, ancilla=3: Toffoli(a,b,t) with measurement-based uncompute
    ops = [g("ccx", 0, 1, 3), g("cx", 3, 2), g("h", 3), m(3, 0),
           iff(0, 1, [g("cz", 0, 1), g("x", 3)])]
    return Program("anduncomp", 4, [0, 1, 2], [0, 1, 2], {"c": [0]}, ops,
                   desc="Toffoli with measurement-based AND uncomputation",
                   family="gadget")


# ------------------------------------------------------- QEC decoders
def _min_weight_table(checks, nq):
    """syndrome value -> minimum-weight set of data qubits to correct.
    checks: list of qubit lists (parity checks)."""
    table = {}
    for w in range(nq + 1):
        for err in itertools.combinations(range(nq), w):
            s = 0
            for i, chk in enumerate(checks):
                if sum(q in err for q in chk) % 2:
                    s |= 1 << i
            table.setdefault(s, err)
        if len(table) == 2 ** len(checks):
            break
    return table


def repetition(d, kind):
    """Distance-d repetition code: syndrome extraction + lookup decoder.
    kind='bit' corrects X errors (ZZ checks); kind='phase' corrects Z errors
    (XX checks)."""
    nq = d
    checks = [[i, i + 1] for i in range(d - 1)]
    ops = []
    for i, chk in enumerate(checks):
        a = nq + i
        if kind == "bit":
            for q in chk:
                ops.append(g("cx", q, a))
        else:
            ops.append(g("h", a))
            for q in chk:
                ops.append(g("cx", a, q))
            ops.append(g("h", a))
        ops.append(m(a, i))
    table = _min_weight_table(checks, nq)
    fix = "x" if kind == "bit" else "z"
    cases = {s: [g(fix, q) for q in err] for s, err in table.items() if s}
    ops.append(sw("syn", cases))
    return Program(f"{kind}flip{d}", 2 * d - 1, list(range(d)), list(range(d)),
                   {"syn": list(range(d - 1))}, ops,
                   desc=f"{kind}-flip repetition code (d={d}) decoder",
                   family="qec")


_FIVE = ["XZZXI", "IXZZX", "XIXZZ", "ZXIXZ"]


def _anticommute(p, q):
    return p != "I" and q != "I" and p != q


def fivequbit():
    """[[5,1,3]] perfect code: 4 stabilizer measurements + 16-case lookup."""
    ops = []
    for i, stab in enumerate(_FIVE):
        a = 5 + i
        ops.append(g("h", a))
        for q, pch in enumerate(stab):
            if pch == "X":
                ops.append(g("cx", a, q))
            elif pch == "Z":
                ops.append(g("cz", a, q))
        ops.append(g("h", a))
        ops.append(m(a, i))
    cases = {}
    for q in range(5):
        for pch in "XYZ":
            s = 0
            for i, stab in enumerate(_FIVE):
                if _anticommute(pch, stab[q]):
                    s |= 1 << i
            cases[s] = [g(pch.lower(), q)]
    assert len(cases) == 15
    ops.append(sw("syn", cases))
    return Program("fivequbit", 9, list(range(5)), list(range(5)),
                   {"syn": [0, 1, 2, 3]}, ops,
                   desc="[[5,1,3]] code decoder", family="qec")


_HAM = [[0, 2, 4, 6], [1, 2, 5, 6], [3, 4, 5, 6]]


def steane():
    """[[7,1,3]] Steane code: Z-type and X-type checks, two lookup decoders."""
    ops = []
    for i, chk in enumerate(_HAM):          # Z checks detect X errors
        a = 7 + i
        for q in chk:
            ops.append(g("cx", q, a))
        ops.append(m(a, i))
    for i, chk in enumerate(_HAM):          # X checks detect Z errors
        a = 10 + i
        ops.append(g("h", a))
        for q in chk:
            ops.append(g("cx", a, q))
        ops.append(g("h", a))
        ops.append(m(a, 3 + i))
    xcases = {s: [g("x", s - 1)] for s in range(1, 8)}
    zcases = {s: [g("z", s - 1)] for s in range(1, 8)}
    ops.append(sw("sx", xcases))
    ops.append(sw("sz", zcases))
    return Program("steane", 13, list(range(7)), list(range(7)),
                   {"sx": [0, 1, 2], "sz": [3, 4, 5]}, ops,
                   desc="[[7,1,3]] Steane code decoder", family="qec")


_SURF_X = [[0, 1, 3, 4], [4, 5, 7, 8], [2, 5], [3, 6]]
_SURF_Z = [[1, 2, 4, 5], [3, 4, 6, 7], [0, 1], [7, 8]]


def surface17():
    """Distance-3 rotated surface code (Surface-17): nine data qubits on a
    3x3 grid (row-major), four Z-type and four X-type stabilizers with one
    ancilla each, and the two minimum-weight lookup-table decoders."""
    ops = []
    for i, chk in enumerate(_SURF_Z):       # Z checks detect X errors
        a = 9 + i
        for q in chk:
            ops.append(g("cx", q, a))
        ops.append(m(a, i))
    for i, chk in enumerate(_SURF_X):       # X checks detect Z errors
        a = 13 + i
        ops.append(g("h", a))
        for q in chk:
            ops.append(g("cx", a, q))
        ops.append(g("h", a))
        ops.append(m(a, 4 + i))
    xt = _min_weight_table(_SURF_Z, 9)
    zt = _min_weight_table(_SURF_X, 9)
    ops.append(sw("sx", {s: [g("x", q) for q in err] for s, err in xt.items() if s}))
    ops.append(sw("sz", {s: [g("z", q) for q in err] for s, err in zt.items() if s}))
    return Program("surface17", 17, list(range(9)), list(range(9)),
                   {"sx": [0, 1, 2, 3], "sz": [4, 5, 6, 7]}, ops,
                   desc="Distance-3 surface code decoder", family="qec")


# ------------------------------------------------------- adaptive algorithms
def ipe(k=4):
    """Iterative phase estimation of U = P(2*pi*phi) on an eigenstate qubit.
    Qubit 0: eigenstate register (input). Qubits 1..k: one ancilla per round.
    Classical input v[0] = phi in [0, 1)."""
    ops = []
    for j in range(k):                      # round j estimates bit j (LSB first)
        a = 1 + j
        ops.append(g("h", a))
        ops.append(g("cp", a, 0, p=[("v", 0, 2 * math.pi * 2 ** (k - 1 - j), 0.0)]))
        for i in range(j):                  # feedback from earlier bits
            ops.append(iff(i, 1, [g("p", a, p=[-math.pi / 2 ** (j - i)])]))
        ops.append(g("h", a))
        ops.append(m(a, j))
    return Program(f"ipe{k}", k + 1, [0], [0], {"c": list(range(k))}, ops,
                   vdim=1, desc=f"Iterative phase estimation ({k} bits)",
                   family="adaptive")


def dqft(nq=4):
    """Semiclassical (measurement-based) inverse QFT followed by readout."""
    ops = []
    for j in range(nq):
        for i in range(j):
            ops.append(iff(i, 1, [g("p", j, p=[-math.pi / 2 ** (j - i)])]))
        ops.append(g("h", j))
        ops.append(m(j, j))
    return Program(f"dqft{nq}", nq, list(range(nq)), [], {"c": list(range(nq))},
                   ops, desc=f"Semiclassical QFT ({nq} qubits)", family="adaptive")


def rus(k=4):
    """Repeat-until-success Rz(theta) by ancilla gadgets: each failed round
    (probability 1/2) applies Rz(-angle) and is retried with a doubled angle.
    Qubit 0: data. Qubits 1..k: ancillas. v[0] = theta / (2*pi)."""
    def round_(j):
        a = 1 + j
        ang = ("v", 0, 2 * math.pi * 2 ** j, 0.0)
        body = [g("h", a), g("rz", a, p=[ang]), g("cx", 0, a), m(a, j)]
        if j + 1 < k:
            body.append(iff(j, 1, round_(j + 1)))
        else:
            body.append(iff(j, 1, [g("rz", 0, p=[("v", 0, 2 * math.pi * 2 ** k, 0.0)])]))
        return body
    return Program(f"rus{k}", k + 1, [0], [0], {"c": list(range(k))}, round_(0),
                   vdim=1, desc=f"Repeat-until-success Rz (<= {k} rounds)",
                   family="adaptive")


def all_subjects():
    return [teleport(), tgate(), lrcnot(), anduncompute(),
            repetition(3, "bit"), repetition(5, "bit"), repetition(7, "bit"),
            repetition(3, "phase"), repetition(5, "phase"), repetition(7, "phase"),
            fivequbit(), steane(), ipe(4), dqft(4), rus(4)]


# ------------------------------------------- programs with fractional ceilings
def usd():
    """Unambiguous discrimination of |0> and |+> (Nielsen & Chuang, Sec. 2.2.6)
    followed by re-preparation of the identified state (measure and resend).
    POVM: E1 = c |1><1| ("it was |+>"), E2 = c |-><-| ("it was |0>"),
    E3 = I - E1 - E2 (inconclusive), c = sqrt(2) / (1 + sqrt(2)).
    Qubit 0: input and output; qubit 1: ancilla of the first measurement."""
    c = math.sqrt(2) / (1 + math.sqrt(2))
    th = 2 * math.asin(math.sqrt(c))
    al = math.atan(1 / math.sqrt(1 - c))
    ops = [g("ry", 1, p=[th / 2]), g("cx", 0, 1), g("ry", 1, p=[-th / 2]), g("cx", 0, 1),   # controlled-Ry
           m(1, 0),
           iff(0, 1, [g("x", 0), g("h", 0)],                      # E1: resend |+>
               [g("ry", 0, p=[2 * al]), g("x", 0), m(0, 1),       # second, projective measurement
                iff(1, 1, [g("x", 0)],                            # E2: resend |0>
                    [g("h", 0)])])]                               # inconclusive: guess |+>
    return Program("usd", 2, [0], [0], {"c": [0, 1]}, ops,
                   desc="Unambiguous state discrimination and resend", family="frac")


def qpe_ising(n, jt=0.5, ht=0.5):
    """Two rounds of iterative phase estimation on one Trotter step
    V = exp(-i jt sum Z_i Z_{i+1}) exp(-i ht sum X_i) of the transverse-field
    Ising chain on n qubits (the input), with the usual phase feedback and a
    correction conditioned on each estimated bit."""
    def cv(a, reps):                        # controlled-V^reps
        out = []
        for _ in range(reps):
            for i in range(n):
                out += [g("h", i), g("crz", a, i, p=[2 * ht]), g("h", i)]
            for i in range(n - 1):
                out += [g("cx", i, i + 1), g("crz", a, i + 1, p=[2 * jt]), g("cx", i, i + 1)]
        return out
    a0, a1 = n, n + 1
    ops = [g("h", a0)] + cv(a0, 2) + [g("h", a0), m(a0, 0)]
    ops += [g("h", a1)] + cv(a1, 1) + [iff(0, 1, [g("p", a1, p=[-math.pi / 2])]), g("h", a1), m(a1, 1)]
    ops += [iff(0, 1, [g("z", 0)]), iff(1, 1, [g("x", n - 1)])]
    return Program(f"qpeising{n}", n + 2, list(range(n)), list(range(n)), {"c": [0, 1]}, ops,
                   desc=f"Phase estimation on an Ising Trotter step ({n} qubits)", family="frac")


def frac_subjects():
    """Programs whose ceilings lie strictly between 0 and 1 and depend on the
    input."""
    return [usd(), qpe_ising(2), qpe_ising(3)]


def extra_subjects():
    """Subjects added later."""
    return [surface17()] + frac_subjects()


def by_name(name):
    for s in all_subjects() + extra_subjects():
        if s.name == name:
            return s
    raise KeyError(name)
