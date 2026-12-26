import sys, json, numpy as np
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as H, instance as I
sys.path.insert(0, "/workspace/x_j1j2_100/research/weak-magnets"); import tri; sys.path.insert(0, "/workspace/x_j1j2_100/research/square-j1j2"); import cells
for iid, name in [("J1J2/triangular_100_P_0.125", "tri-10x10-0.125"), ("J1J2/square_100_P_0.45", "sq-10x10-0.45")]:
    inst = None
    import glob
    fs = glob.glob("/workspace/x_dense_3d_14_38/verifier1143/instances/**/*.json", recursive=True)
    for f in fs:
        try:
            d = json.load(open(f))
        except Exception: continue
        if isinstance(d, dict) and d.get("instance_id") == iid: inst = d; break
    if inst is None:
        lat = iid.split("/")[1].split("_")[0]
        inst = {"instance_id": iid, "model": "J1J2", "lattice": lat, "n_sites": 100, "boundary": "P", "params": {"J2": float(iid.split("_")[-1])}}
    sl = H.spin_lattice(inst)
    vb1 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nn"]); vb2 = sorted(tuple(sorted((a, b))) for a, b, *_ in sl["nnn"])
    if name.startswith("tri"):
        b1, b2 = tri.bonds(10, 10); ob1 = sorted(tuple(sorted(q[:2])) for q in b1); ob2 = sorted(tuple(sorted(q[:2])) for q in b2)
    else:
        L, M, b, J = cells.cell(name); b = np.array(b); ob1 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j == 1); ob2 = sorted(tuple(sorted(map(int, q))) for q, j in zip(b, J) if j != 1)
    print(iid, "J1 bonds", len(vb1), len(ob1), "equal", vb1 == ob1, "| J2 bonds", len(vb2), len(ob2), "equal", vb2 == ob2, "| J1", sl["J1"], "J2", sl["J2"])
