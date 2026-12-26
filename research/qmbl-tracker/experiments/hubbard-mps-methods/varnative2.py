import sys, os, time, shutil
sys.path.insert(0,'/tmp/b2tj')
import numpy as np
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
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
scr='/tmp/b2tj/scr_varn2'
shutil.rmtree(scr, ignore_errors=True)
src='/tmp/b2tj/spex128/hub3x4_U8.0_n10_ysnake/ck'
os.makedirs(scr, exist_ok=True)
for f in os.listdir(src): shutil.copy(f'{src}/{f}', scr)
d = DMRGDriver(scratch=scr, symm_type=SymmetryTypes.SU2, n_threads=2, stack_mem=int(2e9))
d.initialize_system(n_sites=N, n_elec=ne, spin=0)
mpo = d.get_qc_mpo(h1e, g2e, ecore=0.0, iprint=0)
ket = d.load_mps('K', nroots=1)
E = d.expectation(ket, mpo, ket)
ident = d.get_identity_mpo()
# variationally apply H to ket with generous bond dimension
bra = d.copy_mps(ket, tag="BRA")
t=time.time()
for bd in (400, 800):
    res = d.multiply(bra, mpo, ket, n_sweeps=6, bond_dims=[bd], noises=[0.0], tol=1e-10, iprint=0)
    n2 = d.expectation(bra, ident, bra)
    # cross-check: <bra|H|ket> should equal <Hpsi|Hpsi> if bra=Hket exactly
    x = d.expectation(bra, mpo, ket)
    print('bd', bd, 'norm2(bra) %.6f  <bra|H|ket> %.6f  var_norm %.6f  var_cross %.6f  (expect 0.029033)  t %.0fs'%(n2, x, n2-E*E, x-E*E, time.time()-t), flush=True)
