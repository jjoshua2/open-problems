import sys, json
sys.path.insert(0, "/workspace/hubbard/verifier-rs26")
from qrec_verify import hamiltonians as HH
import cells

for j2 in [0.44, 0.46, 0.48, 0.6]:
    fname = f"/workspace/hubbard/qmbl/data/J1J2/square_196_P_{j2}.json"
    inst = json.load(open(fname))
    sl = HH.spin_lattice(inst)
    L, M, b, J = cells.cell(f"sq-14x14-{j2}")
    our_nn = set((min(i, j), max(i, j)) for (i, j), w in zip(b, J) if abs(w - 1.0) < 1e-12)
    our_nnn = set((min(i, j), max(i, j)) for (i, j), w in zip(b, J) if abs(w - j2) < 1e-12)
    ver_nn = set((min(int(a), int(d)), max(int(a), int(d))) for a, d, *_ in sl["nn"])
    ver_nnn = set((min(int(a), int(d)), max(int(a), int(d))) for a, d, *_ in sl["nnn"])
    assert our_nn == ver_nn, f"NN mismatch for {j2}: {len(our_nn)} vs {len(ver_nn)}"
    assert our_nnn == ver_nnn, f"NNN mismatch for {j2}: {len(our_nnn)} vs {len(ver_nnn)}"
    assert abs(float(sl["J2"]) - j2) < 1e-12
    print(f"square_196_P_{j2}: EXACT MATCH (NN={len(ver_nn)}, NNN={len(ver_nnn)}, total={len(ver_nn)+len(ver_nnn)}, J2={sl['J2']})")
