# Subject programs

This file gives, for every program, its source, its definition, its inputs and outputs, its branches with their maximum reach probabilities, and how it was validated.

## Conventions

- A program is a `forq.core.Program`: gates, measurements into classical bits, `if (bit == value)` with an optional else part, and `switch (register)` with one body per value. Qubits that are not inputs start in |0>.
- *Inputs* are the qubits whose state the test chooses; *outputs* are the qubits compared by the oracle. Two programs take, in addition, one classical input in [0, 1).
- *Branches*: each side of an `if` and each case of a `switch` (including the default) is one branch. A classical bit is measured at most once on a path, so the branches taken by a shot are a function of its record.
- *Maximum reach* of a branch is the largest eigenvalue of its reach operator, maximised over the classical input where there is one (`forq/exact.py`, cached in `results/ceilings/`). *Haar reach* is the mean reach probability of a Haar-random input, averaged over branches.
- *Scope*: a program is in the main experiment when the reach probability of at least one branch depends on the input (`scripts/scope.py`, `results/scope.json`). The other programs with a status are run separately.

## Overview

| Program | Qubits | Inputs | Gates | Meas. | Branches | Max. reach (min / mean) | Haar reach | Status |
|---|---|---|---|---|---|---|---|---|
| `teleport` | 3 | 1 | 6 | 2 | 4 | 0.5 / 0.5 | 0.5000 | out of scope |
| `tgate` | 2 | 1 | 4 | 1 | 2 | 0.5 / 0.5 | 0.5000 | out of scope |
| `lrcnot` | 4 | 2 | 7 | 2 | 4 | 0.5 / 0.5 | 0.5000 | out of scope |
| `anduncomp` | 4 | 3 | 5 | 1 | 2 | 0.5 / 0.5 | 0.5000 | out of scope |
| `bitflip3` | 5 | 3 | 7 | 2 | 4 | 1 / 1 | 0.2500 | main experiment |
| `bitflip5` | 9 | 5 | 33 | 4 | 16 | 1 / 1 | 0.0625 | main experiment |
| `bitflip7` | 13 | 7 | 166 | 6 | 64 | 1 / 1 | 0.0156 | main experiment |
| `phaseflip3` | 5 | 3 | 11 | 2 | 4 | 1 / 1 | 0.2500 | main experiment |
| `phaseflip5` | 9 | 5 | 41 | 4 | 16 | 1 / 1 | 0.0625 | main experiment |
| `phaseflip7` | 13 | 7 | 178 | 6 | 64 | 1 / 1 | 0.0156 | main experiment |
| `fivequbit` | 9 | 5 | 39 | 4 | 16 | 1 / 1 | 0.0625 | main experiment |
| `steane` | 13 | 7 | 44 | 6 | 16 | 1 / 1 | 0.1250 | main experiment |
| `ipe4` | 5 | 1 + 1 classical | 18 | 4 | 12 | 1 / 1 | 0.5000 | main experiment |
| `dqft4` | 4 | 4 | 10 | 4 | 12 | 1 / 1 | 0.5000 | main experiment |
| `rus4` | 5 | 1 + 1 classical | 13 | 4 | 8 | 0.062 / 0.234 | 0.2344 | out of scope |
| `surface17` | 17 | 9 | 78 | 8 | 32 | 1 / 1 | 0.0625 | larger subject, run separately |
| `usd` | 2 | 1 | 10 | 2 | 4 | 0.586 / 0.75 | 0.4268 | additional (ceilings below 1) |
| `qpeising2` | 4 | 2 | 34 | 2 | 6 | 0.77 / 0.796 | 0.5000 | additional (ceilings below 1) |
| `qpeising3` | 5 | 3 | 52 | 2 | 6 | 0.991 / 0.992 | 0.5000 | additional (ceilings below 1) |

Gates are counted in the IR, including the gates inside branch bodies.

## Programs

### `teleport`: Quantum teleportation

- **Source.** Bennett et al., Phys. Rev. Lett. 70, 1895 (1993).
- **Definition.** Qubit 0 holds the input; qubits 1 and 2 are prepared in a Bell pair. A Bell measurement of qubits 0 and 1 is followed by `if (mx) X` and `if (mz) Z` on qubit 2, the output.
- **Interface.** 3 qubits; inputs [0]; outputs [2]; classical registers {'mz': [0], 'mx': [1]}.
- **Branches.** Two `if` statements, each with a taken and a not-taken side. 4 branches in total; maximum reach 0.5 for every branch; Haar reach 0.5000.
- **Specification.** The channel from input to output is the identity (fidelity with the specification on Haar inputs).
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0093 (sampling noise alone: 0.0068), 4 measurement paths.
- **Status.** out of scope (largest deviation of a reach probability from its maximum: 3.3e-16).

### `tgate`: T gate by magic-state injection

- **Source.** Bravyi and Kitaev, Phys. Rev. A 71, 022316 (2005); Nielsen and Chuang, Sec. 10.6.
- **Definition.** Qubit 1 is prepared in the magic state T|+>, a CNOT from the input (qubit 0) to it is applied and it is measured; `if (c) S` on qubit 0.
- **Interface.** 2 qubits; inputs [0]; outputs [0]; classical registers {'c': [0]}.
- **Branches.** One `if` statement. 2 branches in total; maximum reach 0.5 for every branch; Haar reach 0.5000.
- **Specification.** The channel on qubit 0 is the T gate.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0045 (sampling noise alone: 0.0046), 2 measurement paths.
- **Status.** out of scope (largest deviation of a reach probability from its maximum: 3.3e-16).

### `lrcnot`: Long-range CNOT by gate teleportation

- **Source.** Gottesman and Chuang, Nature 402, 390 (1999).
- **Definition.** Control on qubit 0, target on qubit 3, a Bell pair on qubits 1 and 2 in between. Two measurements, then `if (a) X` on the target and `if (b) Z` on the control.
- **Interface.** 4 qubits; inputs [0, 3]; outputs [0, 3]; classical registers {'a': [0], 'b': [1]}.
- **Branches.** Two `if` statements. 4 branches in total; maximum reach 0.5 for every branch; Haar reach 0.5000.
- **Specification.** The channel on qubits 0 and 3 is the CNOT gate.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0119 (sampling noise alone: 0.0102), 4 measurement paths.
- **Status.** out of scope (largest deviation of a reach probability from its maximum: 2.2e-16).

### `anduncomp`: Toffoli with measurement-based AND uncomputation

- **Source.** Gidney, Quantum 2, 74 (2018).
- **Definition.** A temporary AND of qubits 0 and 1 is computed into ancilla 3, copied onto the target (qubit 2), and uncomputed by an X-basis measurement of the ancilla with `if (c) { CZ(0,1); X(3) }`.
- **Interface.** 4 qubits; inputs [0, 1, 2]; outputs [0, 1, 2]; classical registers {'c': [0]}.
- **Branches.** One `if` statement. 2 branches in total; maximum reach 0.5 for every branch; Haar reach 0.5000.
- **Specification.** The channel on qubits 0-2 is the Toffoli gate.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0125 (sampling noise alone: 0.0094), 2 measurement paths.
- **Status.** out of scope (largest deviation of a reach probability from its maximum: 2.2e-16).

### `bitflip3`: Bit-flip repetition code, distance 3: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** d data qubits (inputs and outputs) and d-1 ancillas. Ancilla i receives CNOTs from data qubits i and i+1 (the check Z_i Z_{i+1}) and is measured into syndrome bit i. One `switch (syn)` applies, for every non-zero syndrome, X gates on the minimum-weight set of data qubits with that syndrome. The table is generated by enumerating errors by increasing weight (`_min_weight_table`).
- **Interface.** 5 qubits; inputs [0, 1, 2]; outputs [0, 1, 2]; classical registers {'syn': [0, 1]}.
- **Branches.** The 2^(d-1) cases of the switch, including the default (syndrome 0, empty body). 4 branches in total; maximum reach 1 for every branch; Haar reach 0.2500.
- **Specification.** A state of the code space with an X error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0113 (sampling noise alone: 0.0069), 4 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `bitflip5`: Bit-flip repetition code, distance 5: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** d data qubits (inputs and outputs) and d-1 ancillas. Ancilla i receives CNOTs from data qubits i and i+1 (the check Z_i Z_{i+1}) and is measured into syndrome bit i. One `switch (syn)` applies, for every non-zero syndrome, X gates on the minimum-weight set of data qubits with that syndrome. The table is generated by enumerating errors by increasing weight (`_min_weight_table`).
- **Interface.** 9 qubits; inputs [0, 1, 2, 3, 4]; outputs [0, 1, 2, 3, 4]; classical registers {'syn': [0, 1, 2, 3]}.
- **Branches.** The 2^(d-1) cases of the switch, including the default (syndrome 0, empty body). 16 branches in total; maximum reach 1 for every branch; Haar reach 0.0625.
- **Specification.** A state of the code space with an X error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0619 (sampling noise alone: 0.0580), 16 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `bitflip7`: Bit-flip repetition code, distance 7: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** d data qubits (inputs and outputs) and d-1 ancillas. Ancilla i receives CNOTs from data qubits i and i+1 (the check Z_i Z_{i+1}) and is measured into syndrome bit i. One `switch (syn)` applies, for every non-zero syndrome, X gates on the minimum-weight set of data qubits with that syndrome. The table is generated by enumerating errors by increasing weight (`_min_weight_table`).
- **Interface.** 13 qubits; inputs [0, 1, 2, 3, 4, 5, 6]; outputs [0, 1, 2, 3, 4, 5, 6]; classical registers {'syn': [0, 1, 2, 3, 4, 5]}.
- **Branches.** The 2^(d-1) cases of the switch, including the default (syndrome 0, empty body). 64 branches in total; maximum reach 1 for every branch; Haar reach 0.0156.
- **Specification.** A state of the code space with an X error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0305 (sampling noise alone: 0.0284), 64 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `phaseflip3`: Phase-flip repetition code, distance 3: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** As the bit-flip decoder in the X basis: ancilla i is put in |+>, controls CNOTs onto data qubits i and i+1 (the check X_i X_{i+1}), is rotated back and measured. The switch applies Z gates.
- **Interface.** 5 qubits; inputs [0, 1, 2]; outputs [0, 1, 2]; classical registers {'syn': [0, 1]}.
- **Branches.** The 2^(d-1) cases of the switch. 4 branches in total; maximum reach 1 for every branch; Haar reach 0.2500.
- **Specification.** A state of the code space with a Z error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0059 (sampling noise alone: 0.0063), 4 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 9.9e-01).

### `phaseflip5`: Phase-flip repetition code, distance 5: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** As the bit-flip decoder in the X basis: ancilla i is put in |+>, controls CNOTs onto data qubits i and i+1 (the check X_i X_{i+1}), is rotated back and measured. The switch applies Z gates.
- **Interface.** 9 qubits; inputs [0, 1, 2, 3, 4]; outputs [0, 1, 2, 3, 4]; classical registers {'syn': [0, 1, 2, 3]}.
- **Branches.** The 2^(d-1) cases of the switch. 16 branches in total; maximum reach 1 for every branch; Haar reach 0.0625.
- **Specification.** A state of the code space with a Z error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0583 (sampling noise alone: 0.0555), 16 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `phaseflip7`: Phase-flip repetition code, distance 7: syndrome extraction and lookup decoder

- **Source.** Shor, Phys. Rev. A 52, R2493 (1995); Nielsen and Chuang, Sec. 10.1.
- **Definition.** As the bit-flip decoder in the X basis: ancilla i is put in |+>, controls CNOTs onto data qubits i and i+1 (the check X_i X_{i+1}), is rotated back and measured. The switch applies Z gates.
- **Interface.** 13 qubits; inputs [0, 1, 2, 3, 4, 5, 6]; outputs [0, 1, 2, 3, 4, 5, 6]; classical registers {'syn': [0, 1, 2, 3, 4, 5]}.
- **Branches.** The 2^(d-1) cases of the switch. 64 branches in total; maximum reach 1 for every branch; Haar reach 0.0156.
- **Specification.** A state of the code space with a Z error on any single data qubit is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0331 (sampling noise alone: 0.0278), 64 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `fivequbit`: [[5,1,3]] code decoder

- **Source.** Laflamme, Miquel, Paz and Zurek, Phys. Rev. Lett. 77, 198 (1996).
- **Definition.** Five data qubits and four ancillas, one per stabilizer generator XZZXI, IXZZX, XIXZZ, ZXIXZ (ancilla-controlled X and Z gates between two Hadamards). One `switch (syn)` with a case for each of the 15 single-qubit Pauli errors.
- **Interface.** 9 qubits; inputs [0, 1, 2, 3, 4]; outputs [0, 1, 2, 3, 4]; classical registers {'syn': [0, 1, 2, 3]}.
- **Branches.** The 16 cases of the switch. 16 branches in total; maximum reach 1 for every branch; Haar reach 0.0625.
- **Specification.** A state of the code space with any single-qubit Pauli error is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0619 (sampling noise alone: 0.0587), 16 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `steane`: [[7,1,3]] Steane code decoder

- **Source.** Steane, Phys. Rev. Lett. 77, 793 (1996).
- **Definition.** Seven data qubits and six ancillas. Three Z-type checks (Hamming parity checks) are measured into `sx`, three X-type checks into `sz`. `switch (sx)` applies X on data qubit s-1 for syndrome s, `switch (sz)` applies Z likewise.
- **Interface.** 13 qubits; inputs [0, 1, 2, 3, 4, 5, 6]; outputs [0, 1, 2, 3, 4, 5, 6]; classical registers {'sx': [0, 1, 2], 'sz': [3, 4, 5]}.
- **Branches.** Two 8-way switches, 16 cases. 16 branches in total; maximum reach 1 for every branch; Haar reach 0.1250.
- **Specification.** A state of the code space with any single-qubit Pauli error is restored exactly.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0852 (sampling noise alone: 0.0803), 64 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `ipe4`: Iterative phase estimation, 4 bits

- **Source.** Kitaev, arXiv:quant-ph/9511026 (1995); Dobsicek et al., Phys. Rev. A 76, 030306 (2007).
- **Definition.** Qubit 0 is the eigenstate register of U = P(2 pi phi), where phi in [0, 1) is the classical input. Round j uses a fresh ancilla: Hadamard, controlled-U^(2^(3-j)), one phase gate per earlier bit under `if (c_i)`, Hadamard, measurement.
- **Interface.** 5 qubits; inputs [0]; outputs [0]; classical registers {'c': [0, 1, 2, 3]}; one classical input.
- **Branches.** Six `if` statements (round j has j of them), two sides each. 12 branches in total; maximum reach 1 for every branch; Haar reach 0.5000.
- **Specification.** No closed-form specification is checked; the program is cross-checked against Aer.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0100 (sampling noise alone: 0.0082), 16 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 1.0e+00).

### `dqft4`: Semiclassical quantum Fourier transform, 4 qubits

- **Source.** Griffiths and Niu, Phys. Rev. Lett. 76, 3228 (1996).
- **Definition.** Qubit j receives one phase gate per earlier measured bit under `if (c_i)`, then a Hadamard, and is measured. All four qubits are inputs; the result is the classical record, there is no quantum output.
- **Interface.** 4 qubits; inputs [0, 1, 2, 3]; outputs none (the record is the result); classical registers {'c': [0, 1, 2, 3]}.
- **Branches.** Six `if` statements, two sides each. 12 branches in total; maximum reach 1 for every branch; Haar reach 0.5000.
- **Specification.** No closed-form specification is checked; the program is cross-checked against Aer.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0124 (sampling noise alone: 0.0091), 16 measurement paths.
- **Status.** main experiment (largest deviation of a reach probability from its maximum: 8.4e-01).

### `rus4`: Repeat-until-success Rz rotation, at most 4 rounds

- **Source.** Repeat-until-success circuits: Paetznick and Svore, Quantum Inf. Comput. 14, 1277 (2014); the gadget used here is the single-ancilla Rz gadget.
- **Definition.** Round j entangles a fresh ancilla with the data qubit and measures it; on failure (probability 1/2) the data qubit has been rotated the wrong way and the next round runs, nested in the `if`, with a doubled angle. The classical input is theta / 2 pi.
- **Interface.** 5 qubits; inputs [0]; outputs [0]; classical registers {'c': [0, 1, 2, 3]}; one classical input.
- **Branches.** Four nested `if` statements. 8 branches in total; maximum reach at least 0.062, 0.234 on average; Haar reach 0.2344.
- **Specification.** Every path implements Rz(theta) on the data qubit.
- **Validation.** analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0089 (sampling noise alone: 0.0075), 5 measurement paths.
- **Status.** out of scope (largest deviation of a reach probability from its maximum: 5.6e-16).

### `surface17`: Distance-3 rotated surface code (Surface-17) decoder

- **Source.** Tomita and Svore, Phys. Rev. A 90, 062320 (2014).
- **Definition.** Nine data qubits on a 3x3 grid (row-major) and eight ancillas. Z-type checks on {1,2,4,5}, {3,4,6,7}, {0,1}, {7,8} are measured into `sx`; X-type checks on {0,1,3,4}, {4,5,7,8}, {2,5}, {3,6} into `sz`. Two switches apply the minimum-weight X and Z corrections.
- **Interface.** 17 qubits; inputs [0, 1, 2, 3, 4, 5, 6, 7, 8]; outputs [0, 1, 2, 3, 4, 5, 6, 7, 8]; classical registers {'sx': [0, 1, 2, 3], 'sz': [4, 5, 6, 7]}.
- **Branches.** Two 16-way switches, 32 cases. 32 branches in total; maximum reach 1 for every branch; Haar reach 0.0625.
- **Specification.** A state of the code space with any single-qubit Pauli error is restored exactly.
- **Validation.** worst recovery fidelity over single-qubit X/Y/Z errors: 1.000000000000; analyzer vs. Aer, 2000 shots per basis, worst of the Z, X and Y bases: total variation of the record distribution 0.1350 (sampling noise alone: 0.1324); largest deviation of an output-bit probability 0.0230 (standard deviation of one estimate: at most 0.0112); 256 measurement paths.
- **Status.** larger subject, run separately.

### `usd`: Unambiguous discrimination of |0> and |+>, with resend

- **Source.** Nielsen and Chuang, Sec. 2.2.6 (POVM measurements); Ivanovic, Phys. Lett. A 123, 257 (1987).
- **Definition.** The three-outcome POVM E1 = c|1><1| ("it was |+>"), E2 = c|-><-| ("it was |0>"), E3 = I - E1 - E2 with c = sqrt2/(1+sqrt2) is implemented by a controlled rotation of an ancilla, a measurement, and, if that is inconclusive, a second, projective measurement of the input qubit. The identified state is prepared again on qubit 0 (|+> when inconclusive).
- **Interface.** 2 qubits; inputs [0]; outputs [0]; classical registers {'c': [0, 1]}.
- **Branches.** Two nested `if` statements, two sides each. 4 branches in total; maximum reach between 0.586 and 1; Haar reach 0.4268.
- **Specification.** Branch probabilities equal those of the POVM on Haar inputs; neither |0> nor |+> is ever identified as the other; the resent state is the identified one.
- **Validation.** largest deviation from the POVM probabilities: 4.4e-16; smallest fidelity of the resent state: 1.000000000000; analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0073 (sampling noise alone: 0.0052), 3 measurement paths.
- **Status.** additional (ceilings below 1).

### `qpeising2`: Two rounds of phase estimation on a Trotter step of the Ising chain, 2 qubits

- **Source.** Iterative phase estimation as for `ipe4`; the unitary is one first-order Trotter step V = exp(-i J sum Z_i Z_{i+1}) exp(-i h sum X_i) of the transverse-field Ising chain with J = h = 0.5.
- **Definition.** The n system qubits are inputs and outputs. Round 1 applies controlled-V^2 from a fresh ancilla and measures it; round 2 applies controlled-V with the phase feedback `if (c0) P(-pi/2)`. Then `if (c0) Z` on the first and `if (c1) X` on the last system qubit.
- **Interface.** 4 qubits; inputs [0, 1]; outputs [0, 1]; classical registers {'c': [0, 1]}.
- **Branches.** Three `if` statements, two sides each. 6 branches in total; maximum reach between 0.77 and 0.895; Haar reach 0.5000.
- **Specification.** P(c0 = 0) equals (1 + Re<psi|V^2|psi>)/2 on Haar inputs.
- **Validation.** largest deviation of P(c0 = 0): 1.9e-15; analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0101 (sampling noise alone: 0.0091), 4 measurement paths.
- **Status.** additional (ceilings below 1).

### `qpeising3`: Two rounds of phase estimation on a Trotter step of the Ising chain, 3 qubits

- **Source.** Iterative phase estimation as for `ipe4`; the unitary is one first-order Trotter step V = exp(-i J sum Z_i Z_{i+1}) exp(-i h sum X_i) of the transverse-field Ising chain with J = h = 0.5.
- **Definition.** The n system qubits are inputs and outputs. Round 1 applies controlled-V^2 from a fresh ancilla and measures it; round 2 applies controlled-V with the phase feedback `if (c0) P(-pi/2)`. Then `if (c0) Z` on the first and `if (c1) X` on the last system qubit.
- **Interface.** 5 qubits; inputs [0, 1, 2]; outputs [0, 1, 2]; classical registers {'c': [0, 1]}.
- **Branches.** Three `if` statements, two sides each. 6 branches in total; maximum reach between 0.991 and 0.994; Haar reach 0.5000.
- **Specification.** P(c0 = 0) equals (1 + Re<psi|V^2|psi>)/2 on Haar inputs.
- **Validation.** largest deviation of P(c0 = 0): 3.0e-15; analyzer vs. Aer, 20000 shots, worst of the Z, X and Y bases: total variation 0.0122 (sampling noise alone: 0.0119), 4 measurement paths.
- **Status.** additional (ceilings below 1).
