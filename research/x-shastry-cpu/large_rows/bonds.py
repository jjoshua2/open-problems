import json, numpy as np, sys
import cells
V="/workspace/x_dense_3d_14_38/verifier1143"; sys.path.insert(0,V)
from qrec_verify import hamiltonians as H
for n in ["square_256_P_J0.7_Jd1","square_256_P_J0.8_Jd1","square_324_P_J0.8_Jd1","square_400_O_J0.8_Jd1","square_144_P_J0.7_Jd1"]:
    inst=json.load(open(f"/workspace/hubbard/qmbl/data/ShastrySutherland/{n}.json"))
    sysm=H.build(inst); N=sysm.n_sites; L=int(round(N**.5))
    lat=H.spin_lattice(inst)
    vb=set((min(i,j),max(i,j),round(float(lat['J1']),6)) for i,j,_ in lat['nn'])|set((min(i,j),max(i,j),round(float(lat['J2']),6)) for i,j,_ in lat['nnn'])
    Lc,M,b,J=cells.cell(f"ss-{L}x{L}-{inst['params']['J']}")
    cb=set((min(i,j),max(i,j),round(float(q),6)) for (i,j),q in zip(b,J))
    print(n, inst['boundary'], 'verifier',len(vb),'route',len(cb),'same set',vb==cb, 'onlyV',len(vb-cb),'onlyR',len(cb-vb))
    if vb!=cb: print('  V',sorted(vb-cb)[:8]); print('  R',sorted(cb-vb)[:8])
