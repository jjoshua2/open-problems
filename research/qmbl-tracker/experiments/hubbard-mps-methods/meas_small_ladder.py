"""measure E/var of converged small-system ladder with the verifier's exact contraction"""
import sys, os, time
os.environ.setdefault('JAX_PLATFORMS','cpu')
sys.path.insert(0, '/tmp/ri-devin/verifier')
import numpy as np, json
from qrec_verify import mps as M
import h5py
inst = {"model":"Hubbard","lattice":"rectangular-3x4","n_sites":12,"boundary":"O",
        "params":{"Nf":5,"U":8},"instance_id":"Hubbard/rectangular-3x4_12_O_5_8"}
E0 = -8.027878286269
out=[]
for chi in (8,16,32,128):
    path=f'/tmp/b2tj/specl_chi{chi}.h5'
    if not os.path.exists(path): print('missing',path); continue
    f = M.load(path, inst)
    with h5py.File(path) as h: order = list(np.asarray(h['site_order']))
    mpo = M.build_mpo(inst, order)
    t=time.time()
    r1 = M.contract(f, mpo)
    t1=time.time()-t
    t=time.time()
    r2 = M.contract(f, mpo, layers=2)
    t2=time.time()-t
    E = r1['value']; H2 = r2['value']; var = H2 - E*E
    gap = E - E0
    row = dict(chi=chi, E=E, var=var, gap=gap, omega=var/gap if gap>0 else None, t1=t1, t2=t2, chimax=f.chi_max)
    out.append(row)
    print(f"chi{chi}: E {E:.9f} gap {gap:.6f} var {var:.6e} omega {var/gap:.3f} (times {t1:.1f}/{t2:.1f}s)")
json.dump(out, open('/tmp/b2tj/small_ladder_meas.json','w'), indent=1)
print('saved')
