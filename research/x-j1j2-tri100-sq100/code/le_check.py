import sys, json, glob, numpy as np
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
import netket as nk
from qrec_verify import hamiltonians as HH
sys.path.insert(0, "/workspace/x_j1j2_100/research/weak-magnets"); import pair
sys.path.insert(0, "/workspace/x_j1j2_100/research/weak-magnets/entry")
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp, state
def inst_of(iid):
    lat = iid.split("/")[1].split("_")[0]
    return {"instance_id": iid, "model": "J1J2", "lattice": lat, "n_sites": 100, "boundary": "P", "params": {"J2": float(iid.split("_")[-1])}}
def check(iid, hostfile, label):
    z = np.load(hostfile); N = 100
    sysd = HH.build(inst_of(iid)); H = sysd.hamiltonian
    L, M, b, J = None, None, None, None
    import importlib
    if "tri" in iid:
        sys.path.insert(0, "/workspace/x_j1j2_100/research/weak-magnets"); import cells as cw
    else:
        sys.path.insert(0, "/workspace/x_j1j2_100/research/square-j1j2"); import cells as cw
    L, M, b, J = cw.cell(str(z["name"]))
    b = np.array(b); K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), J); K = K + K.T
    c = pair.Cell(N, b, J, z["f"])
    x = np.array(z["x"][:16], np.int32)
    x, o, a, xs = c.run(x, pair.HOST, 3, 50, 4, 5, 0, mode=0)
    X = np.ascontiguousarray(xs.reshape(-1, N)[:48])
    out, r, e = c.probe(X, pair.HOST)
    ours = out[:, 2]          # S.S total
    # verifier operator: connected elements from NetKet
    xp, mels = H.get_conn_padded(X.astype(np.float64))
    p = {k: jnp.asarray(v) for k, v in dict(f=z["f"], K=K, t=0., m=0., q=1., s=0., w=0., k=1e9).items()}
    fn = state.build({"n_sites": N})
    lp0 = np.asarray(fn(p, jnp.asarray(X)))
    flat = xp.reshape(-1, N)
    lpc = np.concatenate([np.asarray(fn(p, jnp.asarray(flat[k:k+256]))) for k in range(0, len(flat), 256)]).reshape(xp.shape[:2])
    ratio = np.exp(lpc - lp0[:, None])
    El_pauli = np.sum(mels * ratio, axis=1).real
    ver = El_pauli / 4.0
    d = np.abs(ver - ours)
    print(label, "n", len(X), "max|dE| S.S total", d.max(), " ours mean/site", ours.mean()/N, " verifier mean/site", ver.mean()/N, flush=True)
    return d.max()
for ax, ay in ((1, 1), (1, -1), (-1, 1)):
    check("J1J2/triangular_100_P_0.125", f"/workspace/x_j1j2_100/runs/tri10_host_{ax}_{ay}.npz", f"tri10 bc {ax},{ay}")
