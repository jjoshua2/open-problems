"""The verifier's `score` with its own local energies, checks and gates; only the walk is ours, because one amplitude of the summed state costs six local energies.
cscore.py STATE.npz (own format) PACKAGE INSTANCE.json SEED MIN_SAMPLES MAX_HOURS OUT.json [sweeps per step]
One step: (1) pick position s with p ~ psi1(T_s x)^2 and move x there, (2) sweeps of the ordinary Metropolis walk of psi1 (reversible for psi1^2), (3) accept the end point with min(1, r(new)/r(old)), r = Psi^2 / sum_s psi1(T_s x)^2.
Steps 1 and 2 are reversible for the sum in r, so the walk has exactly Psi^2 as its distribution. Psi is the package's log psi, the function that the verifier measures."""
import sys, os, json, time, numpy as np
V = os.environ.get("QREC", "/home/user/scratch/verifier-frozen"); sys.path[:0] = [V]
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, netket as nk, hubbf as H
from sym import Sym
import op_verify
st, pk, inst, seed, nmin, hours, out = sys.argv[1:8]; K = int(sys.argv[8]) if len(sys.argv) > 8 else 4; seed = int(seed)
S = Sym(st); L = S.L; T = S.g.lam; R = S.R; m1 = S.c0 + float(S.d["ce"]) * float(S.d["Ep"]); PRM = [S.perm(0, j) for j in range(T)]; G = np.random.default_rng([seed, 77])
sys.path.append(os.path.abspath(pk)); import importlib.util as iu
sp = iu.spec_from_file_location("pkg_state", os.path.join(pk, "host_state.py")); md = iu.module_from_spec(sp); sp.loader.exec_module(md); LP = md.build(os.path.join(pk, "state.npz"))
S.c0 = m1                                                    # psi1: the parent's local energy at its mean
enc = lambda x: np.concatenate([x >> 1, x & 1], 1).astype(np.int8)
class Walk:
    def __init__(w, nc):
        w.x = H.random_conf(S.g.lat, nc, S.st.N // 2, S.st.N // 2, seed); w.r = H.seeds(nc, seed); S.st.run(w.x, w.r, burn=60, ns=0, eloc=False); R.run(S.C, m1, w.x, w.r, burn=60, ns=0, eloc=False); w.l, w.q = w.look(w.x); w.acc = []; w.nc = nc
    def look(w, x):
        l1 = np.array([S.psi(S.apply(p, 0, x)[0], eloc=False)[0] for p in PRM]); lP = np.asarray(LP(enc(x))).real; m = l1.max(0); M = m + .5 * np.log(np.exp(2 * (l1 - m)).sum(0)); return 2 * (lP - M), np.exp(2 * (l1 - M))
    def step(w):
        s = np.array([G.choice(T, p=q / q.sum()) for q in w.q.T]); y = w.x.copy()
        for j in range(T):
            k = s == j
            if k.any(): y[k] = S.apply(PRM[j], 0, w.x[k])[0]
        R.run(S.C, m1, y, w.r, burn=K, ns=0, eloc=False); l, q = w.look(y); ok = np.log(G.random(w.nc)) < l - w.l; w.x = np.where(ok[:, None], y, w.x).astype(np.int8); w.l = np.where(ok, l, w.l); w.q = np.where(ok, q, w.q); w.acc.append(ok.mean())
if __name__ == "__main__":
    from qrec_verify import score as Q
    walk = None
    def sample(vs, *, chain_length=None, n_samples=None, n_discard_per_chain=None):
        global walk
        t = time.time(); nc = vs.sampler.n_chains
        if walk is None: walk = Walk(nc); print("[walk] start, psi1 walk from random configurations, %.0f s" % (time.time() - t), flush=True)
        X = []
        for _ in range(chain_length): walk.step(); X.append(enc(walk.x))
        vs._samples = jnp.asarray(np.stack(X, 1)).astype(vs.hilbert._local_states.dtype if hasattr(vs.hilbert, "_local_states") else jnp.int8); print("[walk] %d steps, %.0f s, accepted %.2f" % (chain_length, time.time() - t, np.mean(walk.acc[-chain_length:])), flush=True); return vs._samples
    nk.vqs.MCState.sample = sample; old = Q.sampler_description
    Q.sampler_description = lambda *a, **k: f"own walk: {K} sweeps of the state without the Hamiltonian term at a drawn stripe position, accepted against the full state, 64 chains"
    sys.argv = ["op_verify.py", "score", "--instance-file", inst, "--state", f"python:{pk}/host_state.py:build", "--params", f"{pk}/state.npz", "--seed", str(seed), "--chunk-size", "32768", "--host-chunk", "65536", "--min-samples", nmin, "--max-hours", hours, "--out", out, "--progress", out[:-5] + ".progress"]
    op_verify.main()
