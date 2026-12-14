"""Core IR for dynamic quantum circuits and an exact path-enumerating analyzer.

IR
--
A program is a list of ops over `n` qubits and a set of named classical
registers.  Ops:
  ("g", name, qubits, params)          unitary gate
  ("m", qubit, clbit)                  measurement into a global clbit index
  ("if", (clbit, value), body, orelse) branch on one classical bit
  ("sw", regname, {value: body}, default_body_or_None)  switch on a register

Gate parameters are either floats or ("v", index, scale, offset), meaning
scale * v[index] + offset where v is the classical input vector.

Every clbit is measured at most once on any path, so the set of branches a
shot takes is a function of its classical record.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

SQ2 = 1 / math.sqrt(2)


# ----------------------------------------------------------------- gates
def _rot(axis, th):
    c, s = math.cos(th / 2), math.sin(th / 2)
    if axis == "x":
        return np.array([[c, -1j * s], [-1j * s, c]])
    if axis == "y":
        return np.array([[c, -s], [s, c]], dtype=complex)
    return np.array([[np.exp(-1j * th / 2), 0], [0, np.exp(1j * th / 2)]])


def _ctrl(u):
    k = u.shape[0]
    m = np.eye(2 * k, dtype=complex)
    m[k:, k:] = u
    return m


_X = np.array([[0, 1], [1, 0]], dtype=complex)
_Y = np.array([[0, -1j], [1j, 0]])
_Z = np.diag([1, -1]).astype(complex)
_H = np.array([[1, 1], [1, -1]], dtype=complex) * SQ2
_S = np.diag([1, 1j])
_T = np.diag([1, np.exp(1j * math.pi / 4)])
_FIXED = {
    "id": np.eye(2, dtype=complex),
    "x": _X, "y": _Y, "z": _Z, "h": _H,
    "s": _S, "sdg": _S.conj().T, "t": _T, "tdg": _T.conj().T,
    "cx": _ctrl(_X), "cy": _ctrl(_Y), "cz": _ctrl(_Z), "ch": _ctrl(_H),
    "ccx": _ctrl(_ctrl(_X)),
    "swap": np.array([[1, 0, 0, 0], [0, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1]],
                     dtype=complex),
}


def gate_matrix(name, params=()):
    """Matrix with the first listed qubit as the most significant index."""
    if name in _FIXED:
        return _FIXED[name]
    if name in ("rx", "ry", "rz"):
        return _rot(name[1], params[0])
    if name == "p":
        return np.diag([1, np.exp(1j * params[0])])
    if name == "cp":
        return _ctrl(np.diag([1, np.exp(1j * params[0])]))
    if name == "crz":
        return _ctrl(_rot("z", params[0]))
    raise ValueError(name)


def resolve(params, v):
    out = []
    for p in params:
        if isinstance(p, tuple):
            _, i, scale, off = p
            out.append(scale * float(v[i]) + off)
        else:
            out.append(float(p))
    return tuple(out)


# ----------------------------------------------------------------- program
@dataclass
class Program:
    name: str
    n: int                      # total qubits
    inputs: list                # input qubits (arbitrary initial state)
    outputs: list               # qubits observed at the end
    cregs: dict                 # name -> list of global clbit indices
    ops: list
    vdim: int = 0               # number of classical inputs
    vrange: tuple = (0.0, 1.0)
    desc: str = ""
    family: str = ""

    @property
    def nclbits(self):
        return sum(len(b) for b in self.cregs.values())

    def reg_value(self, reg, record):
        return sum(((record >> c) & 1) << i for i, c in enumerate(self.cregs[reg]))

    # -- static branch enumeration ------------------------------------
    def branches(self):
        out = []

        def walk(ops, prefix):
            for i, op in enumerate(ops):
                sid = f"{prefix}{i}"
                if op[0] == "if":
                    out.append((sid, "T"))
                    out.append((sid, "F"))
                    walk(op[2], sid + "T.")
                    walk(op[3], sid + "F.")
                elif op[0] == "sw":
                    nvals = 2 ** len(self.cregs[op[1]])
                    for val in sorted(op[2]):
                        out.append((sid, val))
                        walk(op[2][val], f"{sid}c{val}.")
                    if len(op[2]) < nvals:
                        out.append((sid, "D"))
                        if op[3]:
                            walk(op[3], sid + "D.")
        walk(self.ops, "")
        return out

    def branches_of(self, record):
        """Branches taken by a shot with the given classical record."""
        key = record
        cache = self.__dict__.setdefault("_bcache", {})
        if key in cache:
            return cache[key]
        out = []

        def walk(ops, prefix):
            for i, op in enumerate(ops):
                sid = f"{prefix}{i}"
                if op[0] == "if":
                    c, val = op[1]
                    if ((record >> c) & 1) == val:
                        out.append((sid, "T"))
                        walk(op[2], sid + "T.")
                    else:
                        out.append((sid, "F"))
                        walk(op[3], sid + "F.")
                elif op[0] == "sw":
                    val = self.reg_value(op[1], record)
                    if val in op[2]:
                        out.append((sid, val))
                        walk(op[2][val], f"{sid}c{val}.")
                    else:
                        out.append((sid, "D"))
                        if op[3]:
                            walk(op[3], sid + "D.")
        walk(self.ops, "")
        cache[key] = frozenset(out)
        return cache[key]

    def stats(self):
        g = m = 0

        def walk(ops):
            nonlocal g, m
            for op in ops:
                if op[0] == "g":
                    g += 1
                elif op[0] == "m":
                    m += 1
                elif op[0] == "if":
                    walk(op[2]); walk(op[3])
                elif op[0] == "sw":
                    for b in op[2].values():
                        walk(b)
                    if op[3]:
                        walk(op[3])
        walk(self.ops)
        return {"gates": g, "meas": m, "branches": len(self.branches())}


# ----------------------------------------------------------------- simulator
def _axis(n, q):
    return 1 + (n - 1 - q)


def apply_gate(state, n, mat, qubits):
    """state: (B, 2, ..., 2); qubit q lives on axis 1 + (n-1-q)."""
    k = len(qubits)
    axes = [_axis(n, q) for q in qubits]
    m = mat.reshape((2,) * (2 * k))
    out = np.tensordot(m, state, axes=(list(range(k, 2 * k)), axes))
    # result axes: k gate-output axes, then the remaining state axes in order
    return np.moveaxis(out, list(range(k)), axes)


COMPACT_ABOVE = 13      # all programs of the candidate pool use the plain representation


def embed_inputs(prog, in_states, compact=None):
    """in_states: (B, 2**len(inputs)) with inputs[0] as least significant bit.
    Returns a (B, 2, ..., 2) state with all other qubits in |0>; in compact
    form the axes of the other qubits have size 1 (see run_paths)."""
    B = in_states.shape[0]
    k = len(prog.inputs)
    compact = prog.n > COMPACT_ABOVE if compact is None else compact
    shape = [B] + [1 if compact else 2] * prog.n
    for q in prog.inputs:
        shape[_axis(prog.n, q)] = 2
    full = np.zeros(shape, dtype=complex)
    st = in_states.reshape((B,) + (2,) * k)   # axes: inputs[k-1] ... inputs[0]
    idx = [slice(None)] + [0] * prog.n
    for q in prog.inputs:
        idx[_axis(prog.n, q)] = slice(None)
    # order of sliced axes in `full` follows axis order = decreasing qubit index
    order = sorted(prog.inputs, reverse=True)
    src = [1 + (k - 1 - prog.inputs.index(q)) for q in order]
    full[tuple(idx)] = np.transpose(st, [0] + src)
    return full


def _expand(st, ax, bit):
    """Give a collapsed (size-1) axis its two levels back; the amplitude sits at `bit`."""
    shape = list(st.shape); shape[ax] = 2
    out = np.zeros(shape, dtype=st.dtype)
    idx = [slice(None)] * st.ndim
    idx[ax] = bit
    out[tuple(idx)] = np.squeeze(st, axis=ax)
    return out


def run_paths(prog, state, v=(), tol=1e-14):
    """Enumerate all measurement paths exactly.

    Returns a list of (record, state) where state is the unnormalised
    post-path state.  Records are ints over global clbits.

    A qubit whose axis has size 1 is in a known basis state (|0> on entry,
    the measured value after a measurement) and is not stored; its axis is
    expanded when a gate touches it.  With a full (B, 2, ..., 2) input this
    never happens and the function is the plain enumeration; `embed_inputs`
    hands out the compact form for programs with more than COMPACT_ABOVE
    qubits.  Output qubits are always expanded in the returned states.
    """
    n = prog.n
    results = []
    col0 = {q: 0 for q in range(n) if state.shape[_axis(n, q)] == 1}

    def exec_ops(ops, i, st, rec, cont, col):
        while i < len(ops):
            op = ops[i]
            kind = op[0]
            if kind == "g":
                for q in op[2]:
                    if q in col:
                        col = dict(col)
                        st = _expand(st, _axis(n, q), col.pop(q))
                st = apply_gate(st, n, gate_matrix(op[1], resolve(op[3], v)), op[2])
            elif kind == "m":
                if op[1] in col:                      # known basis state: one outcome
                    rec = rec | (col[op[1]] << op[2])
                    i += 1
                    continue
                ax = _axis(n, op[1])
                for bit in (0, 1):
                    idx = [slice(None)] * st.ndim
                    if col0:                          # compact: drop the measured axis
                        idx[ax] = slice(bit, bit + 1)
                        br = st[tuple(idx)]
                        ncol = {**col, op[1]: bit}
                    else:
                        idx[ax] = 1 - bit
                        br = st.copy()
                        br[tuple(idx)] = 0
                        ncol = col
                    if np.abs(br).max() > tol:
                        exec_ops(ops, i + 1, br, rec | (bit << op[2]), cont, ncol)
                return
            elif kind == "if":
                c, val = op[1]
                body = op[2] if ((rec >> c) & 1) == val else op[3]
                exec_ops(body, 0, st, rec, [(ops, i + 1)] + cont, col)
                return
            elif kind == "sw":
                val = prog.reg_value(op[1], rec)
                body = op[2].get(val, op[3] or [])
                exec_ops(body, 0, st, rec, [(ops, i + 1)] + cont, col)
                return
            i += 1
        if cont:
            nxt_ops, nxt_i = cont[0]
            exec_ops(nxt_ops, nxt_i, st, rec, cont[1:], col)
        else:
            for q in prog.outputs:
                if q in col:
                    st = _expand(st, _axis(n, q), col[q])
            results.append((rec, st))

    exec_ops(prog.ops, 0, state, 0, [], col0)
    exec_ops = None     # break the closure's reference cycle so states are freed promptly
    return results


_BASIS = {
    "Z": None,
    "X": _H,
    "Y": _H @ _S.conj().T,
}


def branch_probs(prog, paths, blist=None):
    """Exact reach probability of each branch. Returns dict branch -> (B,)"""
    blist = blist or prog.branches()
    B = paths[0][1].shape[0] if paths else 1
    out = {b: np.zeros(B) for b in blist}
    for rec, st in paths:
        p = (np.abs(st) ** 2).reshape(B, -1).sum(1)
        for b in prog.branches_of(rec):
            out[b] += p
    return out


def record_probs(paths):
    B = paths[0][1].shape[0]
    return {rec: (np.abs(st) ** 2).reshape(B, -1).sum(1) for rec, st in paths}


def output_dists(prog, paths, basis):
    """dict record -> (B, 2**len(outputs)) joint probabilities of the record and
    the outcome of measuring the output qubits in the given Pauli basis."""
    n = prog.n
    out = {}
    mat = _BASIS[basis]
    keep = [_axis(n, q) for q in prog.outputs]
    drop = tuple(a for a in range(1, n + 1) if a not in keep)
    for rec, st in paths:
        if mat is not None:
            for q in prog.outputs:
                st = apply_gate(st, n, mat, [q])
        p = np.abs(st) ** 2
        if drop:
            p = p.sum(axis=drop)
        p = p.reshape(p.shape[0], -1)
        out[rec] = out[rec] + p if rec in out else p
    return out


def tv_distance(d1, d2):
    """Total variation distance per batch element between two output dists."""
    keys = set(d1) | set(d2)
    tot = 0.0
    for k in keys:
        a, b = d1.get(k), d2.get(k)
        if a is None:
            tot = tot + b.sum(1)
        elif b is None:
            tot = tot + a.sum(1)
        else:
            tot = tot + np.abs(a - b).sum(1)
    return 0.5 * tot


def reduced_states(prog, paths):
    """dict record -> (B, d, d) unnormalised reduced density matrix on outputs."""
    n = prog.n
    keep = [_axis(n, q) for q in prog.outputs]
    rest = [a for a in range(1, n + 1) if a not in keep]
    out = {}
    for rec, st in paths:
        B = st.shape[0]
        m = np.transpose(st, [0] + keep + rest).reshape(B, 2 ** len(keep), -1)
        rho = m @ m.conj().transpose(0, 2, 1)
        out[rec] = out[rec] + rho if rec in out else rho
    return out


def _factors(prog, st):
    """(B, d, r) matrix of a path state: output qubits x remaining qubits."""
    n = prog.n
    keep = [_axis(n, q) for q in prog.outputs]
    rest = [a for a in range(1, n + 1) if a not in keep]
    return np.transpose(st, [0] + keep + rest).reshape(st.shape[0], 2 ** len(keep), -1)


def _lowrank_trace_norm(a, b):
    """|| a a^+ - b b^+ ||_1 per batch element for factors a (B, d, ra) and
    b (B, d, rb): the non-zero eigenvalues of C J C^+ with C = [a b] and
    J = diag(+1, -1) are those of the small matrix J C^+ C."""
    c = np.concatenate([a, b], axis=2)
    g = c.conj().transpose(0, 2, 1) @ c
    g[:, a.shape[2]:, :] *= -1
    return np.abs(np.linalg.eigvals(g)).sum(axis=1)


def trace_distance(prog, paths1, paths2, tol=1e-12):
    """Trace distance per batch element between the classical-quantum output
    states sum_r |r><r| (x) rho_r of two programs, where r is the classical
    record and rho_r the unnormalised reduced state of the output qubits.
    This is the largest total variation distance that any measurement of the
    output qubits (together with the record) can produce."""
    def collect(paths):
        out = {}
        for rec, st in paths:
            m = _factors(prog, st)
            cols = np.flatnonzero((np.abs(m) ** 2).sum(axis=(0, 1)) > tol)
            out.setdefault(rec, []).append(m[:, :, cols])
        return {r: np.concatenate(ms, axis=2) for r, ms in out.items()}
    f1, f2 = collect(paths1), collect(paths2)
    B = paths1[0][1].shape[0]
    tot = np.zeros(B)
    for rec in set(f1) | set(f2):
        a, b = f1.get(rec), f2.get(rec)
        if a is None or b is None:
            x = a if b is None else b
            tot += (np.abs(x) ** 2).sum(axis=(1, 2))
        elif a.shape[2] == 1 and b.shape[2] == 1:
            # rank one: || |a><a| - |b><b| ||_1 = sqrt((na + nb)^2 - 4 |<a|b>|^2)
            a, b = a[:, :, 0], b[:, :, 0]
            na, nb = (np.abs(a) ** 2).sum(1), (np.abs(b) ** 2).sum(1)
            ov = np.abs((a.conj() * b).sum(1)) ** 2
            tot += np.sqrt(np.maximum((na + nb) ** 2 - 4 * ov, 0.0))
        elif prog.n > COMPACT_ABOVE and a.shape[2] + b.shape[2] < a.shape[1]:
            tot += _lowrank_trace_norm(a, b)
        else:
            diff = a @ a.conj().transpose(0, 2, 1) - b @ b.conj().transpose(0, 2, 1)
            tot += np.abs(np.linalg.eigvalsh(diff)).sum(axis=1)
    return 0.5 * tot


# ----------------------------------------------------------------- inputs
def haar_states(rng, B, k):
    z = rng.normal(size=(B, 2 ** k)) + 1j * rng.normal(size=(B, 2 ** k))
    return z / np.linalg.norm(z, axis=1, keepdims=True)


def prep_state(k, gates):
    """State of k input qubits (local indices) after applying prep gates to
    |0..0>.  Returned as (2**k,) with local qubit 0 least significant.
    A gate is (name, qubits, params); the name "pr" denotes a Pauli rotation
    exp(-i theta/2 P) where `qubits` are the support and params =
    (theta, letters) with one letter in "xyz" per support qubit."""
    st = np.zeros((1,) + (2,) * k, dtype=complex)
    st[(0,) * (k + 1)] = 1
    for name, qs, ps in gates:
        if name == "pr":
            th, letters = ps
            pst = st
            for q, ch in zip(qs, letters):
                pst = apply_gate(pst, k, _FIXED[ch], [q])
            st = math.cos(th / 2) * st - 1j * math.sin(th / 2) * pst
        else:
            st = apply_gate(st, k, gate_matrix(name, ps), list(qs))
    return st.reshape(-1)


# ----------------------------------------------------------------- ceilings
def branch_ceilings(prog, v=()):
    """lambda_max of the reach effect E_b for every branch (fixed v)."""
    k = len(prog.inputs)
    basis = np.eye(2 ** k, dtype=complex)
    paths = run_paths(prog, embed_inputs(prog, basis), v)
    blist = prog.branches()
    E = {b: np.zeros((2 ** k, 2 ** k), dtype=complex) for b in blist}
    for rec, st in paths:
        F = st.reshape(2 ** k, -1)
        G = F.conj() @ F.T
        for b in prog.branches_of(rec):
            E[b] += G
    return {b: float(np.linalg.eigvalsh(E[b])[-1]) for b in blist}
