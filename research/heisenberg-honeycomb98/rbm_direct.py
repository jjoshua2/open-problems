"""Direct Metropolis sample of the Marshall RBM times the switched local-energy factor.
Starts from stored host samples. Chains are updated together in small batches.
Energies are Pauli totals.
"""
import sys, json, os, time, resource
import numpy as np
sys.path.insert(0, "/workspace/hubbard/honeycomb")
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import jax.numpy as jnp, flax, netket as nk
from hc_model import build_model
from qrec_verify import hamiltonians as HH

SEED = int(sys.argv[1])
T = float(sys.argv[2])
CHAINS = int(os.environ.get("CHAINS", "8"))
BURN = int(os.environ.get("BURN", "8"))
NSAMP = int(os.environ.get("NSAMP", "6"))
THIN = int(os.environ.get("THIN", "1"))
M0 = float(os.environ.get("M0", "-213.55168510559585"))
Q = float(os.environ.get("Q", "609.3444325909812"))

inst = json.load(open("/workspace/x_dense_3d_14_38/verifier1143/instances/Heisenberg/honeycomb-7x7_98_P.json"))
sysm = HH.build(inst)
model = build_model()
vs = nk.vqs.MCState(nk.sampler.MetropolisExchange(sysm.hilbert, graph=sysm.graph, n_chains=8, d_max=1), model, n_samples=8, seed=SEED)
vs.variables = flax.serialization.from_bytes(vs.variables, open("/workspace/hubbard/honeycomb/hc_heis.msgpack", "rb").read())
H = sysm.hamiltonian
bonds = np.array(sorted({tuple(sorted(e)) for e in sysm.graph.edges()}), np.int32)
N = 98
rng = np.random.default_rng(1000 + SEED)
host = np.load("runs/rbm_host.npz")["samps"].astype(np.int8)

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

def F_of(el, R):
    u = el - M0
    a = 1.0 / (1.0 + (R / Q) ** 2)
    return np.exp(-T * a * u) * (1.0 - T * (1.0 - a) * u)

def dressed_logabs(X):
    el, R, *_ = elR(X)
    la = lp(X).real
    F = F_of(el, R)
    return la + np.log(np.abs(F) + 1e-300)

def dressed_energy(X):
    out = []
    for x in np.asarray(X):
        el, R, xp, mels, lp0, ratio, same = elR(x[None])
        n, nc, _ = xp.shape
        flat = xp.reshape(-1, N)
        e2, r2 = [], []
        for i in range(0, len(flat), 4):
            ee, rr, *_ = elR(flat[i:i+8])
            e2.append(ee); r2.append(rr)
        e2 = np.concatenate(e2).reshape(n, nc)
        r2 = np.concatenate(r2).reshape(n, nc)
        F0 = F_of(el, R)
        F2 = F_of(e2, r2)
        contrib = mels * ratio * (F2 / F0[:, None])
        Ed = np.sum(np.where(same, mels, 0.0), axis=1)
        Eoff = np.sum(np.where(same, 0.0, contrib), axis=1)
        out.append(float((Ed + Eoff).real[0]))
    return np.array(out)

def sweep(X, LA):
    acc = 0
    tries = 0
    C = len(X)
    for _ in range(N):
        Y = X.copy()
        valid = np.zeros(C, bool)
        for c in range(C):
            b = int(rng.integers(0, len(bonds)))
            i, j = int(bonds[b, 0]), int(bonds[b, 1])
            if X[c, i] != X[c, j]:
                Y[c, i] = -Y[c, i]
                Y[c, j] = -Y[c, j]
                valid[c] = True
        tries += C
        if not valid.any():
            continue
        la2 = dressed_logabs(Y[valid])
        idx = np.where(valid)[0]
        accept = np.log(rng.random(len(idx))) < 2.0 * (la2 - LA[idx])
        for k, c in enumerate(idx):
            if accept[k]:
                X[c] = Y[c]
                LA[c] = la2[k]
                acc += 1
    return X, LA, acc / tries

t0 = time.time()
print("start", SEED, T, "chains", CHAINS, flush=True)
pick = rng.choice(len(host), CHAINS, replace=False)
X = host[pick].copy()
LA = dressed_logabs(X)
for s in range(BURN):
    X, LA, ac = sweep(X, LA)
    if s % 2 == 1 or s == 0:
        print(f"burn {s+1}/{BURN} acc {ac:.3f} {time.time()-t0:.1f}s rssMB {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024:.0f}", flush=True)

Es = np.zeros((CHAINS, NSAMP))
accs = []
for s in range(NSAMP):
    for _ in range(THIN):
        X, LA, ac = sweep(X, LA)
        accs.append(ac)
    Es[:, s] = dressed_energy(X)
    print(f"sample {s+1}/{NSAMP} mean {Es[:, :s+1].mean():.4f} {time.time()-t0:.1f}s", flush=True)

cm = Es.mean(1)
mean = float(cm.mean())
se = float(cm.std(ddof=1) / np.sqrt(CHAINS))
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024
print(f"RESULT seed {SEED} t {T}: Pauli {mean:.6f} +- {se:.6f} per-site-SS {mean/392:.8f} acc {np.mean(accs):.3f} chains {CHAINS} nsamp {NSAMP} rssMB {rss:.0f} time {time.time()-t0:.1f}s", flush=True)
np.savez(f"runs/rbm_direct_s{SEED}_t{T}.npz", Es=Es, mean=mean, se=se, t=T, seed=SEED, m0=M0, q=Q, X=X)
