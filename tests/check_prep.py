"""Check the analyzer's preparation-circuit states against Qiskit, including
the CX-ladder synthesis of Pauli rotations used on Aer."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import forq  # noqa
import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Statevector
from forq import core, fuzz, qk

rng = np.random.default_rng(0)
worst = 0
for _ in range(300):
    k = int(rng.integers(1, 8))
    prep = [fuzz.rand_gate(rng, k) for _ in range(15)] + [("x", (0,), ()), ("ry", (k - 1,), (0.3,))]
    qc = QuantumCircuit(k)
    for n, qs, ps in prep:
        if n == "pr":
            qk.pauli_rotation(qc, list(qs), ps[1], ps[0])
        else:
            getattr(qc, n)(*ps, *qs)
    worst = max(worst, 1 - abs(np.vdot(Statevector(qc).data, core.prep_state(k, prep))))
print(f"prep_state vs Qiskit Statevector: max infidelity over 300 random circuits = {worst:.2e}")
assert worst < 1e-9
