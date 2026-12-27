import json, sys
sys.path.insert(0, "/workspace/x_dense_3d_14_38/verifier1143")
from qrec_verify import hamiltonians as H
from cells_open import cell_open
inst = json.load(open("/workspace/hubbard/qmbl/data/ShastrySutherland/square_400_O_J0.8_Jd1.json"))
lat = H.spin_lattice(inst)
vb = set((min(i,j), max(i,j), round(float(lat["J1"]),6)) for i,j,_ in lat["nn"]) | set((min(i,j), max(i,j), round(float(lat["J2"]),6)) for i,j,_ in lat["nnn"])
b, J = cell_open(20, 0.8)
cb = set((min(i,j), max(i,j), round(float(q),6)) for (i,j), q in zip(b, J))
print("open400 verifier", len(vb), "route", len(cb), "same set", vb == cb, len(vb - cb), len(cb - vb))
