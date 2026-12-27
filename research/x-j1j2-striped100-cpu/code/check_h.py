import sys, json, numpy as np
V = "/workspace/x_dense_3d_14_38/verifier1143"
sys.path.insert(0, V)
from qrec_verify import hamiltonians as HH
import jas
L = int(sys.argv[1]); J2 = float(sys.argv[2]); iid = sys.argv[3]
inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{iid}.json"))
sl = HH.spin_lattice(inst)
print(sl.keys())
b, J = jas.square(L, J2)
vb1 = sorted(tuple(sorted((a, c))) for a, c, *_ in sl["nn"]); vb2 = sorted(tuple(sorted((a, c))) for a, c, *_ in sl["nnn"])
ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1); ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
print("bonds J1", vb1 == ob1, "J2", vb2 == ob2, "J", sl.get("J1"), sl.get("J2"))
# connected elements: compare our local energy for a random Jastrow with verifier
sysd = HH.build(inst); H = sysd.hamiltonian
jm = jas.Jas(L, J2, 0); rng = np.random.default_rng(1); Vm = rng.normal(0, .1, (L*L, L*L)); Vm = (Vm + Vm.T) / 2; np.fill_diagonal(Vm, 0); jm.setv(Vm)
X = jm.start(24, 3)
out, r = jm.evaluate(X)
xs = X.astype(np.float64)
xp, mels = H.get_conn_padded(xs)
flat = xp.reshape(-1, L*L).astype(int)
o2, _ = jm.evaluate(flat)
lp_c = o2[:, 2] + 1j * np.pi * (o2[:, 3] < 0); lp0 = out[:, 2] + 1j * np.pi * (out[:, 3] < 0)
ratio = np.exp(lp_c - np.repeat(lp0, xp.shape[1])).reshape(xp.shape[:2])
El = np.sum(mels * ratio, axis=1).real
scale = np.median(El / out[:, 0])
print("scale ver/ours", scale, "max|diff| after /4 if needed", np.abs(El / 4 - out[:, 0]).max(), np.abs(El - out[:, 0]).max())
