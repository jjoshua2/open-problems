import sys, json
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as HH
import cells
for j2 in (0.44, 0.46):
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/square_144_P_{j2}.json"))
    sl = HH.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"])
    vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    L, M, b, J = cells.cell(f"sq-12x12-{j2}")
    ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1)
    ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
    print(f"sq-12x12-{j2}: sites {L*M} J1 {len(vb1)}/{len(ob1)} match={vb1 == ob1}, J2 {len(vb2)}/{len(ob2)} match={vb2 == ob2}, sl_J2={sl['J2']}, ours J2={sorted(set(np for np in J[J!=1].round(6)))}", flush=True)
