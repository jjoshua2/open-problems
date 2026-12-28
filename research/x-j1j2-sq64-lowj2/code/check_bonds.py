import sys, json
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as HH
import cells

for j2, fname in [
    (0.6, "square_100_P_0.6.json"),
    (0.44, "square_100_P_0.44.json"),
    (0.46, "square_100_P_0.46.json"),
    (0.48, "square_100_P_0.48.json"),
]:
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{fname}"))
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    L, M, b, J = cells.cell(f"sq-10x10-{j2}")
    ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1)
    ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
    assert vb1 == ob1 and vb2 == ob2, f"Mismatch on {j2}"
    print(f"sq-10x10-{j2}: J1={len(ob1)} match=True, J2={len(ob2)} match=True, sl_J2={sl['J2']}")
