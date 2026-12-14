"""Export IR programs to Qiskit dynamic circuits and execute them on Aer."""
from __future__ import annotations

import numpy as np
from qiskit import ClassicalRegister, QuantumCircuit, QuantumRegister
from qiskit_aer import AerSimulator

from .core import resolve

_BACKEND = None


def backend():
    global _BACKEND
    if _BACKEND is None:
        _BACKEND = AerSimulator(method="statevector", max_parallel_threads=1)
    return _BACKEND


def _emit(qc, prog, ops, v, qr, cl):
    for op in ops:
        kind = op[0]
        if kind == "g":
            getattr(qc, op[1])(*resolve(op[3], v), *[qr[q] for q in op[2]])
        elif kind == "m":
            qc.measure(qr[op[1]], cl[op[2]])
        elif kind == "if":
            c, val = op[1]
            if op[3]:
                with qc.if_test((cl[c], val)) as else_:
                    _emit(qc, prog, op[2], v, qr, cl)
                with else_:
                    _emit(qc, prog, op[3], v, qr, cl)
            else:
                with qc.if_test((cl[c], val)):
                    _emit(qc, prog, op[2], v, qr, cl)
        elif kind == "sw" and getattr(qc, "lower_switch", False):
            # devices without switch_case: one if_test on the register per case
            assert not op[3]
            for val, body in op[2].items():
                with qc.if_test((qc.cregs_by_name[op[1]], val)):
                    _emit(qc, prog, body, v, qr, cl)
        elif kind == "sw":
            with qc.switch(qc.cregs_by_name[op[1]]) as case:
                for val, body in op[2].items():
                    with case(val):
                        _emit(qc, prog, body, v, qr, cl)
                if op[3]:
                    with case(case.DEFAULT):
                        _emit(qc, prog, op[3], v, qr, cl)


def pauli_rotation(qc, qubits, letters, theta):
    """exp(-i theta/2 P) with standard gates: basis change, CX ladder, Rz."""
    for q, ch in zip(qubits, letters):
        if ch == "x":
            qc.h(q)
        elif ch == "y":
            qc.sdg(q); qc.h(q)
    for a, b in zip(qubits, qubits[1:]):
        qc.cx(a, b)
    qc.rz(theta, qubits[-1])
    for a, b in reversed(list(zip(qubits, qubits[1:]))):
        qc.cx(a, b)
    for q, ch in zip(qubits, letters):
        if ch == "x":
            qc.h(q)
        elif ch == "y":
            qc.h(q); qc.s(q)


def to_qiskit(prog, v=(), prep=None, in_state=None, basis=None, lower_switch=False):
    """Build the Qiskit circuit: input preparation, program, optional final
    measurement of the output qubits in a Pauli basis."""
    qr = QuantumRegister(prog.n, "q")
    qc = QuantumCircuit(qr)
    cl = {}
    qc.cregs_by_name = {}
    qc.lower_switch = lower_switch
    for name, bits in prog.cregs.items():
        reg = ClassicalRegister(len(bits), name)
        qc.add_register(reg)
        qc.cregs_by_name[name] = reg
        for i, b in enumerate(bits):
            cl[b] = reg[i]
    if in_state is not None:
        qc.initialize(np.asarray(in_state), [qr[q] for q in prog.inputs])
    if prep:
        for name, qs, ps in prep:
            tq = [qr[prog.inputs[q]] for q in qs]
            if name == "pr":
                pauli_rotation(qc, tq, ps[1], ps[0])
            else:
                getattr(qc, name)(*ps, *tq)
    _emit(qc, prog, prog.ops, v, qr, cl)
    if basis is not None and prog.outputs:
        out = ClassicalRegister(len(prog.outputs), "out")
        qc.add_register(out)
        for i, q in enumerate(prog.outputs):
            if basis == "X":
                qc.h(qr[q])
            elif basis == "Y":
                qc.sdg(qr[q]); qc.h(qr[q])
            qc.measure(qr[q], out[i])
    return qc


def run_counts(circuits, shots, seed=None):
    """Run circuits on Aer; return one dict {int(bitstring): count} each.
    Bit i of the integer is global clbit i (program clbits first, then 'out')."""
    job = backend().run(circuits, shots=shots, seed_simulator=seed)
    res = job.result()
    out = []
    for i in range(len(circuits)):
        counts = res.get_counts(i)
        out.append({int(k.replace(" ", ""), 2): c for k, c in counts.items()})
    return out
