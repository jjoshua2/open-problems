"""Host local energy of the square-j1j2 pair code vs the v1.14.3 J1-J2 operator."""
import sys, json, numpy as np
V = "/workspace/x_dense_3d_14_38/verifier1143"
sys.path.insert(0, V)
from qrec_verify import hamiltonians as HH
CODE = "/workspace/x_j1j2_open144_p400/work/research/x-j1j2-open144-p400/code"
sys.path.insert(0, CODE)
import pair, cells, fit, obcs2
import jax; jax.config.update("jax_enable_x64", True)
import jax.numpy as jnp
sys.path.insert(0, CODE + "/entry")
import state

def bonds_equal(iid, name):
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{iid.split('/')[1]}.json"))
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    L, M, b, J = cells.cell(name)
    b = np.array(b)
    ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1)
    ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
    print(iid, "J1", len(vb1), len(ob1), vb1 == ob1, "J2", len(vb2), len(ob2), vb2 == ob2, "couplings", sl.get("J1"), sl.get("J2"), flush=True)
    return inst

def check(iid, name):
    inst = bonds_equal(iid, name)
    L, M, b, J = cells.cell(name)
    N = L * M
    f = obcs2.fbcs(L, M, False, d=.5, dxy=.2)[0] if name.startswith("sqo-") else fit.bcs(L, M)
    b = np.array(b)
    K = np.zeros((N, N)); np.add.at(K, (b[:, 0], b[:, 1]), J); K = K + K.T
    c = pair.Cell(N, b, J, f)
    x = c.start(16, 5)
    x, o, a, xs = c.run(x, pair.HOST, 3, 40, 3, 4, 0, mode=0)
    X = np.ascontiguousarray(xs.reshape(-1, N)[:16])
    out, r, e = c.probe(X, pair.HOST)
    ours = out[:, 0]
    sysd = HH.build(inst)
    H = sysd.hamiltonian
    xp, mels = H.get_conn_padded(X.astype(np.float64))
    p = {k: jnp.asarray(v) for k, v in dict(f=f, K=K, t=0., m=0., q=1., s=0., w=0., k=1e9).items()}
    fn = state.build({"n_sites": N})
    lp0 = np.asarray(fn(p, jnp.asarray(X)))
    flat = xp.reshape(-1, N)
    lpc = np.concatenate([np.asarray(fn(p, jnp.asarray(flat[k:k+128]))) for k in range(0, len(flat), 128)]).reshape(xp.shape[:2])
    ratio = np.exp(lpc - lp0[:, None])
    El_pauli = np.sum(mels * ratio, axis=1).real
    ver = El_pauli / 4.0
    d = np.abs(ver - ours)
    d2 = np.abs(ver - out[:, 2])
    print(name, "n", len(X), "max|dE| col0", d.max(), "col2", d2.max(), "ours/site", ours.mean()/N, "ver/site", ver.mean()/N, "probe cols", out[0], flush=True)

for iid, name in [("J1J2/square_144_O_0.3", "sqo-12x12-0.3"), ("J1J2/square_400_P_0.5", "sq-20x20-0.5")]:
    check(iid, name)
