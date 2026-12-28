import sys, json, numpy as np
V = "/workspace/x_dense_3d_14_38/verifier1143"
sys.path.insert(0, V)
from qrec_verify import hamiltonians as HH
import cells
for iid, name in [("J1J2/square_196_P_0.55","sq-14x14-0.55"),("J1J2/square_256_P_0.55","sq-16x16-0.55"),("J1J2/square_324_P_0.6","sq-18x18-0.6"),("J1J2/square_324_P_0.55","sq-18x18-0.55"),("J1J2/square_256_P_0.52","sq-16x16-0.52")]:
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{iid.split('/')[1]}.json"))
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    L, M, b, J = cells.cell(name); b = np.array(b)
    ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1)
    ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
    print(iid, name, "J1", len(vb1), len(ob1), vb1 == ob1, "J2", len(vb2), len(ob2), vb2 == ob2, "J2 values", sorted(set(np.round(J[J!=1],6))), {k: sl[k] for k in sl if k in ("J1","J2","n_sites")}, flush=True)
