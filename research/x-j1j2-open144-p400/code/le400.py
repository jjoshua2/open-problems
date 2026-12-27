import sys, json, numpy as np, resource
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as HH
import pair, cells, fit
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
sys.path.insert(0, "entry")
import state
iid, name = "J1J2/square_400_P_0.5", "sq-20x20-0.5"
inst = json.load(open("/workspace/hubbard/qmbl/data/J1J2/square_400_P_0.5.json"))
L, M, b, J = cells.cell(name); N = L*M; f = fit.bcs(L, M)
b = np.array(b); K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), J); K = K + K.T
c = pair.Cell(N, b, J, f)
x = c.start(4, 5); x, o, a, xs = c.run(x, pair.HOST, 3, 20, 2, 2, 0, mode=0)
X = np.ascontiguousarray(xs.reshape(-1, N)[:4])
out, r, e = c.probe(X, pair.HOST)
ours = out[:, 2]
sysd = HH.build(inst); H = sysd.hamiltonian
xp, mels = H.get_conn_padded(X.astype(np.float64))
p = {k: jnp.asarray(v) for k, v in dict(f=f, K=K, t=0., m=0., q=1., s=0., w=0., k=1e9).items()}
fn = state.build({"n_sites": N})
lp0 = np.asarray(fn(p, jnp.asarray(X)))
flat = xp.reshape(-1, N)
lpc = np.concatenate([np.asarray(fn(p, jnp.asarray(flat[k:k+8]))) for k in range(0, len(flat), 8)]).reshape(xp.shape[:2])
ratio = np.exp(lpc - lp0[:, None])
ver = np.sum(mels * ratio, axis=1).real / 4.0
print(name, "n", len(X), "max|dE|", np.abs(ver - ours).max(), "ours/site", ours.mean()/N, "ver/site", ver.mean()/N, "peak_rss_kb", resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, flush=True)
