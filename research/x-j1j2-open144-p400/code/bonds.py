import sys, json, numpy as np
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as HH
for iid in ["square_144_O_0.3", "square_400_P_0.5", "square_144_P_0.5"]:
    inst = json.load(open(f"/workspace/hubbard/qmbl/data/J1J2/{iid}.json"))
    sl = HH.spin_lattice(inst)
    print(iid, {k: (v if not hasattr(v, '__len__') or len(v) < 5 else len(v)) for k, v in sl.items()})
    nn = sl["nn"]; nnn = sl["nnn"]
    print(" nn", len(nn), nn[:3], " nnn", len(nnn), nnn[:3])
