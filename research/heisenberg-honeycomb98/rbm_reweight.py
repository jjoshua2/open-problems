"""Reweighted estimate of the dressed RBM energy from host samples.
Weight is |F|^2. The dressed local energy is evaluated on those host configurations.
This is a cross-check, not a dressed-state Markov chain.
"""
import sys, json, os, time, resource
import numpy as np
sys.path.insert(0, "/workspace/hubbard/honeycomb")
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import jax.numpy as jnp, flax, netket as nk
from hc_model import build_model
from qrec_verify import hamiltonians as HH

SEED = int(sys.argv[1])
TS = [float(x) for x in sys.argv[2].split(",")]
M0 = -213.55168510559585
Q = 609.3444325909812
inst = json.load(open("/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json"))
sysm = HH.build(inst)
model = build_model()
vs = nk.vqs.MCState(nk.sampler.MetropolisExchange(sysm.hilbert, graph=sysm.graph, n_chains=16, d_max=1), model, n_samples=384, n_discard_per_chain=12, seed=SEED)
vs.variables = flax.serialization.from_bytes(vs.variables, open("/workspace/hubbard/honeycomb/hc_heis.msgpack", "rb").read())
H = sysm.hamiltonian
N = 98

def lp(Z):
    Z = np.asarray(Z)
    out = []
    for i in range(0, len(Z), 8):
        out.append(np.asarray(model.apply(vs.variables, jnp.asarray(Z[i:i+8]))))
    return np.concatenate(out)

def elR(X):
    X = np.asarray(X, np.int8)
    xp, mels = H.get_conn_padded(X)
    xp = np.asarray(xp); mels = np.asarray(mels)
    n, nc, _ = xp.shape
    lp0 = lp(X)
    lpc = lp(xp.reshape(-1, N)).reshape(n, nc)
    ratio = np.exp(lpc - lp0[:, None])
    el = np.sum(mels * ratio, axis=1).real
    same = np.all(xp == X[:, None, :], axis=2)
    R = np.sum(np.where(same, 0.0, np.abs(mels * ratio) ** 2), axis=1).real
    return el, R, xp, mels, lp0, ratio, same

def F_of(el, R, t):
    u = el - M0
    a = 1.0 / (1.0 + (R / Q) ** 2)
    return np.exp(-t * a * u) * (1.0 - t * (1.0 - a) * u)

def dressed_energy(x, t):
    el, R, xp, mels, lp0, ratio, same = elR(x[None])
    n, nc, _ = xp.shape
    flat = xp.reshape(-1, N)
    e2, r2 = [], []
    for i in range(0, len(flat), 4):
        ee, rr, *_ = elR(flat[i:i+4])
        e2.append(ee); r2.append(rr)
    e2 = np.concatenate(e2).reshape(n, nc)
    r2 = np.concatenate(r2).reshape(n, nc)
    F0 = F_of(el, R, t)
    F2 = F_of(e2, r2, t)
    contrib = mels * ratio * (F2 / F0[:, None])
    Ed = np.sum(np.where(same, mels, 0.0), axis=1)
    Eoff = np.sum(np.where(same, 0.0, contrib), axis=1)
    return float((Ed + Eoff).real[0]), float(F0[0]), float(el[0])

t0 = time.time()
X = np.asarray(vs.samples).reshape(-1, N).astype(np.int8)
rng = np.random.default_rng(SEED)
idx = rng.choice(len(X), size=min(24, len(X)), replace=False)
X = X[idx]
print(f"seed {SEED} configs {len(X)} sampled {time.time()-t0:.1f}s", flush=True)
rows = {t: [] for t in TS}
hostE = []
for k, x in enumerate(X):
    for t in TS:
        ed, F, eh = dressed_energy(x, t)
        rows[t].append((ed, F))
        if t == TS[0]:
            hostE.append(eh)
    if k % 4 == 3:
        print(f"  {k+1}/{len(X)} {time.time()-t0:.1f}s rssMB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}", flush=True)
hostE = np.array(hostE)
print(f"host on subset Pauli {hostE.mean():.5f} +- {hostE.std(ddof=1)/np.sqrt(len(hostE)):.5f}", flush=True)
for t in TS:
    ed = np.array([a for a, f in rows[t]])
    F = np.array([f for a, f in rows[t]])
    w = F ** 2
    est = np.sum(w * ed) / np.sum(w)
    # jackknife
    n = len(ed)
    jk = []
    for i in range(n):
        m = np.ones(n, bool); m[i] = False
        jk.append(np.sum(w[m] * ed[m]) / np.sum(w[m]))
    jk = np.array(jk)
    se = np.sqrt((n - 1) / n * np.sum((jk - jk.mean()) ** 2))
    ess = (w.sum() ** 2) / np.sum(w ** 2)
    plain = ed.mean(); pse = ed.std(ddof=1) / np.sqrt(n)
    print(f"t={t:.2f} reweighted Pauli {est:.5f} +- {se:.5f}  unweighted dressed-on-host {plain:.5f} +- {pse:.5f}  ESS {ess:.1f}/{n}  rssMB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}", flush=True)
