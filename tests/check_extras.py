"""Checks of the additional subjects,
in the style of check_subjects.py:

  * QEC decoder (surface17): a code state with any
    single-qubit error of the kind the code corrects is restored;
  * usd: branch probabilities and resent states against the textbook POVM;
  * qpeising2/3: P(c0 = 0) equals (1 + Re<psi|V^2|psi>) / 2;
  * analyzer vs Aer on the joint (record, output) distribution.

Results are merged into results/validation_extras.json, so the script can be
run for a few subjects at a time:  python tests/check_extras.py [names...]
"""
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from forq import subjects  # noqa: E402
from forq.core import (apply_gate, embed_inputs, gate_matrix, haar_states,  # noqa: E402
                       output_dists, record_probs, reduced_states, run_paths)
from forq.qk import run_counts, to_qiskit  # noqa: E402

SHOTS = 20000
LARGE_SHOTS = 2000
OUT = "results/validation_extras.json"
names = sys.argv[1:] or [s.name for s in subjects.extra_subjects()]
rng = np.random.default_rng(0)
val = json.load(open(OUT)) if os.path.exists(OUT) else {}


def total_reduced(prog, st, v=()):
    """Reduced output state summed over all records, without keeping them all."""
    tot = None
    for rec, rho in reduced_states(prog, run_paths(prog, embed_inputs(prog, st), v)).items():
        tot = rho[0] if tot is None else tot + rho[0]
    return tot


def qec_single_errors(s):
    k = len(s.inputs)
    red = reduced_states(s, run_paths(s, embed_inputs(s, haar_states(rng, 1, k))))
    rho = max(red.values(), key=lambda r: np.trace(r[0]).real)[0]
    del red
    w, vec = np.linalg.eigh(rho)
    assert w[-2] < 1e-9 * w[-1], "decoded state of one record is not pure"
    code = vec[:, -1]                                   # output order: qubit 0 first
    code_l = np.transpose(code.reshape((1,) + (2,) * k), [0] + list(range(k, 0, -1)))
    paulis = {"bitflip": "x", "phaseflip": "z"}.get(s.name.rstrip("0123456789"), "xyz")
    worst = 1.0
    for q in range(k):
        for pch in paulis:
            st = apply_gate(code_l, k, gate_matrix(pch), [q]).reshape(1, -1)
            f = np.vdot(code, total_reduced(s, st) @ code).real
            worst = min(worst, f)
    return {"errors": paulis, "worst_recovery_fidelity": float(worst)}


def usd_textbook(s):
    c = math.sqrt(2) / (1 + math.sqrt(2))
    psi = haar_states(rng, 64, 1)
    one, minus = np.array([0, 1]), np.array([1, -1]) / math.sqrt(2)
    plus, zero = np.array([1, 1]) / math.sqrt(2), np.array([1, 0])
    paths = run_paths(s, embed_inputs(s, psi))
    rp, red = record_probs(paths), reduced_states(s, paths)
    p1 = sum(p for r, p in rp.items() if r & 1)                 # "it was |+>"
    p2 = sum(p for r, p in rp.items() if not r & 1 and r & 2)   # "it was |0>"
    dev = max(np.abs(p1 - c * np.abs(psi @ one) ** 2).max(),
              np.abs(p2 - c * np.abs(psi @ minus.conj()) ** 2).max())
    fid = 1.0
    for r, rho in red.items():
        tgt = zero if (not r & 1 and r & 2) else plus           # inconclusive: guess |+>
        f = np.einsum("i,bij,j->b", tgt.conj(), rho, tgt).real / np.maximum(rp[r], 1e-300)
        fid = min(fid, f[rp[r] > 1e-9].min())
    for name, st, never in (("0", zero, 1), ("+", plus, 2)):    # no wrong conclusive answer
        q = record_probs(run_paths(s, embed_inputs(s, st.reshape(1, 2).astype(complex))))
        wrong = sum(p[0] for r, p in q.items()
                    if (r & 1 if never == 1 else (not r & 1 and r & 2)))
        dev = max(dev, wrong)
    return {"max_deviation_from_povm": float(dev), "min_fidelity_of_resent_state": float(fid)}


def qpe_first_bit(s, jt=0.5, ht=0.5):
    from scipy.linalg import expm
    n = len(s.inputs)
    X, Z, I = np.array([[0, 1], [1, 0]]), np.diag([1, -1]), np.eye(2)

    def on(mats):                                       # qubit 0 least significant
        out = np.eye(1)
        for q in range(n):
            out = np.kron(mats.get(q, I), out)
        return out
    hx = sum(on({i: X}) for i in range(n))
    hz = sum(on({i: Z, i + 1: Z}) for i in range(n - 1))
    V = expm(-1j * jt * hz) @ expm(-1j * ht * hx)
    psi = haar_states(rng, 64, n)
    rp = record_probs(run_paths(s, embed_inputs(s, psi)))
    p0 = sum(p for r, p in rp.items() if not r & 1)
    k = s.n - n                                         # the first round applies V^(2^(k-1))
    Vp = np.linalg.matrix_power(V, 2 ** (k - 1))
    want = (1 + np.einsum("bi,ij,bj->b", psi.conj(), Vp, psi).real) / 2
    return {"max_deviation_of_first_bit": float(np.abs(p0 - want).max())}


def analyzer_vs_aer(s):
    """Small programs: total variation between the exact and the empirical
    joint (record, output) distribution, as in check_subjects.py.  Programs
    with more than 13 qubits have 2^17 joint outcomes and cost 50 ms per shot
    on Aer, so they use LARGE_SHOTS shots and compare two marginals instead:
    the distribution of the record, and the probability of each output bit."""
    k, no, ncl = len(s.inputs), len(s.outputs), s.nclbits
    large = s.n > 13
    shots = LARGE_SHOTS if large else SHOTS
    psi = haar_states(rng, 1, k)
    paths = run_paths(s, embed_inputs(s, psi))
    worst = worst_ref = None
    bit_dev = 0.0
    for basis in ("Z", "X", "Y"):
        d = output_dists(s, paths, basis)
        counts = run_counts([to_qiskit(s, (), in_state=psi[0], basis=basis)], shots, seed=1)[0]
        emp = {}
        for key, c in counts.items():
            rec, out = key & ((1 << ncl) - 1), key >> ncl
            emp.setdefault(rec, np.zeros(2 ** no))[out] += c / shots
        recs = sorted(set(d) | set(emp))
        zero = np.zeros(2 ** no)
        if large:
            ex = np.array([d[r][0].sum() if r in d else 0.0 for r in recs])
            em = np.array([emp.get(r, zero).sum() for r in recs])
            tv, flat = 0.5 * np.abs(ex - em).sum(), ex / ex.sum()
            pe = sum(d[r][0] for r in d)
            pm = sum(emp.values())
            idx = np.arange(2 ** no)
            for b in range(no):
                one = (idx >> b) & 1 == 1
                bit_dev = max(bit_dev, abs(pe[one].sum() - pm[one].sum()))
        else:
            tv = sum(0.5 * np.abs((d[r][0] if r in d else zero) - emp.get(r, zero)).sum() for r in recs)
            flat = np.concatenate([d[r][0] for r in sorted(d)])
            flat = flat / flat.sum()
        ref = np.mean([0.5 * np.abs(rng.multinomial(shots, flat) / shots - flat).sum()
                       for _ in range(20)])
        if worst is None or tv - ref > worst - worst_ref:
            worst, worst_ref = tv, ref
    out = {"shots": shots, "tv": float(worst), "noise_tv": float(worst_ref), "paths": len(paths)}
    if large:
        out.update(compared="record marginal", max_output_bit_deviation=float(bit_dev),
                   output_bit_sd=float(0.5 / math.sqrt(shots)))
    return out

for name in names:
    s = subjects.by_name(name)
    r = {}
    if s.family == "qec":
        r.update(qec_single_errors(s))
    elif name == "usd":
        r.update(usd_textbook(s))
    else:
        r.update(qpe_first_bit(s))
    r.update(analyzer_vs_aer(s))
    val[name] = r
    print(name, json.dumps(r), flush=True)
    json.dump(val, open(OUT, "w"), indent=1)
