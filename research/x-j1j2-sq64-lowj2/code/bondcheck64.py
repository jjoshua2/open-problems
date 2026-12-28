import sys, json, numpy as np
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as HH
import cells
for j in ["0.1", "0.2", "0.3"]:
    iid = f"J1J2/square_64_P_{j}"; name = f"sq-8x8-{j}"
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/square_64_P_{j}.json"))
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    L, M, b, J = cells.cell(name); b = np.array(b)
    ob1 = sorted(tuple(sorted(map(int, q))) for q, jj in zip(b, J) if jj == 1)
    ob2 = sorted(tuple(sorted(map(int, q))) for q, jj in zip(b, J) if jj != 1)
    print(iid, name, "J1", len(vb1), len(ob1), vb1 == ob1, "J2", len(vb2), len(ob2), vb2 == ob2, "J2 values", sorted(set(np.round(J[J != 1], 6))), "verifier J2", sl.get("J2"), flush=True)
