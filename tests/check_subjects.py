"""Check each subject against its specification and the analyzer against Aer."""
import sys
import time

import numpy as np

import os; sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from forq import core, subjects  # noqa: E402
from forq.core import (apply_gate, branch_ceilings, branch_probs, embed_inputs,  # noqa: E402
                       gate_matrix, haar_states, output_dists, reduced_states,
                       run_paths)
from forq.qk import run_counts, to_qiskit  # noqa: E402

rng = np.random.default_rng(0)


def spec_unitary_check(prog, U):
    """Output state must equal U|psi> on every path (U in local input order,
    first input qubit least significant)."""
    k = len(prog.inputs)
    psi = haar_states(rng, 4, k)
    paths = run_paths(prog, embed_inputs(prog, psi))
    red = reduced_states(prog, paths)
    tot = sum(red.values())
    want = psi @ U.T
    # outputs ordering in reduced_states: axis order of `keep` = prog.outputs order
    # as most-significant first; compare via fidelity with target expressed alike
    kq = len(prog.outputs)
    tgt = want.reshape((4,) + (2,) * k)            # axes inputs[k-1]..inputs[0]
    perm = [1 + (k - 1 - i) for i in range(len(prog.outputs))]
    tgt = np.transpose(tgt, [0] + perm).reshape(4, -1)
    fid = np.einsum("bi,bij,bj->b", tgt.conj(), tot, tgt).real
    return fid.min()


def lsb_matrix(name, order):
    """Gate matrix re-indexed so local qubit 0 is least significant.
    order: qubits (local indices) in the gate's listed order."""
    k = len(order)
    st = np.eye(2 ** k, dtype=complex).reshape((2 ** k,) + (2,) * k)
    out = apply_gate(st, k, gate_matrix(name), order)
    return out.reshape(2 ** k, 2 ** k).T


specs = {
    "teleport": np.eye(2),
    "tgate": gate_matrix("t"),
    "lrcnot": lsb_matrix("cx", [0, 1]),
    "anduncomp": lsb_matrix("ccx", [0, 1, 2]),
}

print("== specification checks")
for s in subjects.all_subjects():
    if s.name in specs:
        print(f"  {s.name:10s} min fidelity to spec = {spec_unitary_check(s, specs[s.name]):.12f}")

print("== QEC: codeword + single error is corrected")
for s in subjects.all_subjects():
    if s.family != "qec":
        continue
    k = len(s.inputs)
    # project a Haar state onto the code space using the decoder itself, then
    # inject each single-qubit error and check the decoder restores the state
    psi = haar_states(rng, 1, k)
    paths = run_paths(s, embed_inputs(s, psi))
    rec0, st0 = max(paths, key=lambda p: np.abs(p[1]).sum())
    # corrected state for any syndrome lies in code space; take path state
    keep = [core._axis(s.n, q) for q in s.outputs]
    rest = [a for a in range(1, s.n + 1) if a not in keep]
    code = np.transpose(st0, [0] + keep + rest).reshape(2 ** k, -1)
    code = code[:, np.abs(code).sum(0).argmax()]
    code = code / np.linalg.norm(code)
    code_t = code.reshape((1,) + (2,) * k)   # axes outputs order = qubit 0 first (MSB)
    # convert to local LSB order (inputs[0] least significant)
    code_l = np.transpose(code_t, [0] + list(range(k, 0, -1))).reshape(1, -1)
    errs = {"bitflip": "x", "phaseflip": "z"}
    paulis = "xyz"
    for key, e in errs.items():
        if s.name.startswith(key):
            paulis = e
    worst = 1.0
    for q in range(k):
        for pch in paulis:
            st = apply_gate(code_l.reshape((1,) + (2,) * k), k, gate_matrix(pch), [q]).reshape(1, -1)
            red = sum(reduced_states(s, run_paths(s, embed_inputs(s, st))).values())
            f = np.einsum("i,ij,j->", code.conj(), red[0], code).real
            worst = min(worst, f)
    print(f"  {s.name:10s} worst recovery fidelity = {worst:.12f}")

print("== RUS: every path implements Rz(2*pi*v)")
s = subjects.by_name("rus4")
for vv in (0.13, 0.41, 0.77):
    psi = haar_states(rng, 4, 1)
    red = sum(reduced_states(s, run_paths(s, embed_inputs(s, psi), [vv])).values())
    tgt = psi @ gate_matrix("rz", [2 * np.pi * vv]).T
    fid = np.einsum("bi,bij,bj->b", tgt.conj(), red, tgt).real
    print(f"  rus4 v={vv} min fidelity to Rz spec = {fid.min():.12f}")

print("== analyzer vs Aer: TV between exact and empirical joint (record, output)")
print("   distribution, next to the TV expected from sampling noise alone")
import json
SHOTS = 20000
val = {}
for s in subjects.all_subjects():
    k = len(s.inputs)
    psi = haar_states(rng, 1, k)
    v = rng.uniform(0, 1, size=s.vdim)
    paths = run_paths(s, embed_inputs(s, psi), v)
    worst, worst_ref = None, None
    no = len(s.outputs)
    for basis in ("Z", "X", "Y"):
        d = output_dists(s, paths, basis)
        qc = to_qiskit(s, v, in_state=psi[0], basis=basis)
        counts = run_counts([qc], SHOTS, seed=1)[0]
        ncl = s.nclbits
        emp = {}
        for key, c in counts.items():
            rec, out = key & ((1 << ncl) - 1), key >> ncl
            # output_dists sums out the non-output axes, so the remaining axes
            # are ordered by decreasing qubit index: with ascending
            # prog.outputs, the Aer 'out' register value is the index itself
            emp.setdefault(rec, np.zeros(2 ** no))[out] += c / SHOTS
        tv = 0.0
        for rec in set(d) | set(emp):
            a = d.get(rec, np.zeros((1, 2 ** no)))[0]
            b = emp.get(rec, np.zeros(2 ** no))
            tv += 0.5 * np.abs(a - b).sum()
        flat = np.concatenate([d[r][0] for r in sorted(d)])
        flat = flat / flat.sum()
        ref = np.mean([0.5 * np.abs(rng.multinomial(SHOTS, flat) / SHOTS - flat).sum()
                       for _ in range(20)])
        if worst is None or tv - ref > worst - worst_ref:
            worst, worst_ref = tv, ref
    val[s.name] = {"tv": worst, "noise_tv": float(worst_ref), "paths": len(paths)}
    st = s.stats()
    print(f"  {s.name:10s} n={s.n:2d} br={st['branches']:3d} paths={len(paths):3d} "
          f"TV(analyzer, Aer)={worst:.4f}  sampling-noise TV={worst_ref:.4f}")
os.makedirs("results", exist_ok=True)
json.dump({"shots": SHOTS, "subjects": val}, open("results/validation.json", "w"), indent=1)

print("== branch ceilings")
for s in subjects.all_subjects():
    t0 = time.time()
    if s.vdim:
        best = {}
        for phi in np.linspace(0, 1, 33)[:-1]:
            c = branch_ceilings(s, [phi])
            for b, x in c.items():
                best[b] = max(best.get(b, 0), x)
        ceil = best
    else:
        ceil = branch_ceilings(s)
    # Haar and basis-state reach for comparison
    k = len(s.inputs)
    v = [0.3] * s.vdim
    haar = branch_probs(s, run_paths(s, embed_inputs(s, haar_states(rng, 64, k)), v))
    basis = branch_probs(s, run_paths(s, embed_inputs(s, np.eye(2 ** k, dtype=complex)), v))
    vals = np.array(list(ceil.values()))
    hm = np.array([haar[b].mean() for b in ceil])
    bm = np.array([basis[b].max() for b in ceil])
    print(f"  {s.name:10s} ceil min/mean={vals.min():.3f}/{vals.mean():.3f} "
          f"Haar mean reach={hm.mean():.3f} (min {hm.min():.3f}) "
          f"best basis state={bm.mean():.3f} (min {bm.min():.3f})  [{time.time()-t0:.1f}s]")
