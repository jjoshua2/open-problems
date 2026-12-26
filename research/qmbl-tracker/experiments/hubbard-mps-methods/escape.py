"""escape test: reload the plateaued chi64 state, apply noise, re-clean — does it drop below the plateau?"""
import sys, shutil
sys.path.insert(0,'/tmp/b2tj')
import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
Lx, Ly, U, ne, chi = 3, 4, 8.0, 10, 64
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
scr = '/tmp/b2tj/scr_ct3'
d = DMRGDriver(scratch=scr, symm_type=SymmetryTypes.SU2, n_threads=2, stack_mem=int(2e9))
d.initialize_system(n_sites=N, n_elec=ne, spin=0)
mpo = d.get_qc_mpo(h1e, g2e, ecore=0.0, iprint=0)
ket = d.load_mps('K', nroots=1)
print('loaded plateaued state; noise-restart test')
Es=[]
for i, nz in enumerate([1e-4]*3+[1e-5]*2+[0.0]*15):
    E = d.dmrg(mpo, ket, n_sweeps=1, bond_dims=[chi], noises=[nz], thrds=[1e-8], tol=1e-9, iprint=0)
    E = float(np.ravel(E)[0]); Es.append(E/N)
    print('sw',i+1,'n%.0e'%nz if nz else 'cl','%.9f'%(E/N),'gap_mHa %.3f'%((E/N+0.6689898589)*1000),flush=True)
plateau = -0.667520995
print('verdict: final %s plateau by %.3f mHa' % ('BELOW' if Es[-1]<plateau-1e-5 else 'AT', (plateau-Es[-1])*1000))
