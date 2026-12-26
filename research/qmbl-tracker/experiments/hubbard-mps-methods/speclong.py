"""converge 3x4 n10 U8 at given chi with long schedule, export. python speclong.py chi"""
import sys, os, time, shutil
sys.path.insert(0,'/tmp/b2tj')
import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
chi = int(sys.argv[1])
Lx, Ly, U, ne = 3, 4, 8.0, 10
N = Lx*Ly
def _make_ysnake(Lx, Ly):
    order = [x*Ly + y for y in range(Ly) for x in (range(Lx) if y%2==0 else range(Lx-1,-1,-1))]
    pos = {s: k for k, s in enumerate(order)}
    return lambda x, y: pos[x*Ly + y]
ix = _make_ysnake(Lx, Ly)
nn = [(ix(x,y), ix(x+a,y+b)) for x in range(Lx) for y in range(Ly) for a,b in ((1,0),(0,1)) if x+a<Lx and y+b<Ly]
h1e = np.zeros((N, N))
for i, j in nn: h1e[i, j] = h1e[j, i] = -1.0
g2e = np.zeros((N, N, N, N))
for i in range(N): g2e[i, i, i, i] = U
scr = f'/tmp/b2tj/scr_slx{chi}'
shutil.rmtree(scr, ignore_errors=True)
d = DMRGDriver(scratch=scr, symm_type=SymmetryTypes.SU2, n_threads=2, stack_mem=int(2e9))
d.initialize_system(n_sites=N, n_elec=ne, spin=0)
mpo = d.get_qc_mpo(h1e, g2e, ecore=0.0, iprint=0)
ket = d.get_random_mps(tag="K", bond_dim=chi, nroots=1)
sched = [1e-3]*4+[1e-4]*3+[1e-5]*3+[0.0]*34
Es=[]
for nz in sched:
    E = d.dmrg(mpo, ket, n_sweeps=1, bond_dims=[chi], noises=[nz], thrds=[1e-8], tol=1e-9, iprint=0)
    E = float(np.ravel(E)[0]); Es.append(E/N)
# convergence check: last-3 drops
drops=[(Es[-4]-Es[-3]),(Es[-3]-Es[-2]),(Es[-2]-Es[-1])]
print('chi%d final %.9f drops %.2e %.2e %.2e'%(chi,Es[-1],drops[0],drops[1],drops[2]),flush=True)
# save into hubrun-compatible layout for hubexport
out = f'/tmp/b2tj/spex{chi}/hub3x4_U8.0_n10_ysnake'
import os, json, shutil as sh
sh.rmtree(out, ignore_errors=True)
os.makedirs(f'{out}/ck', exist_ok=True)
ket.save_data(); ket.info.save_data(f'{scr}/K-mps_info.bin')
for f in os.listdir(scr):
    if '.MPS.' in f or 'K-mps_info' in f or '.MPS.INFO.' in f:
        sh.copy(f'{scr}/{f}', f'{out}/ck')
json.dump({'done': len(sched), 'log': [[chi, e] for e in Es], 'expectation_per_site': Es[-1]}, open(f'{out}/state.json','w'))
print('saved for export', flush=True)
