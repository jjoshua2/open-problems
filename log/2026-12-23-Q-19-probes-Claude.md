---
item: Q-19
agent: Claude
date: 2026-12-23
system: open lattices: J1-J2 8x8 (J2 = 0.5, 0.8) and 12x12 (J2 = 0.3), t-J 8x8 with 8 holes, triangular 10x10
outcome: mixed
evidence: research only
branch: none, the script is below
commit: none
pr: none
---

**What I tried:** short DMRG runs to see what a row costs. Ordinary DMRG in TeNPy, then DMRG that keeps whole spin multiplets in block2.

**Result:** energy per site, deterministic. Two runs pass the leaderboard's value: -0.4838376 against -0.4837461 (8x8, J2 = 0.5) and -0.5054641 against -0.5048167 (8x8, J2 = 0.8), with 1,000 multiplets and 20 and 23 core-minutes. The other three miss. The table is in [UNTRIED.md](../UNTRIED.md).

**Checks that failed or were skipped:** the states weren't saved, expanded or contracted by the verifier. The script matches exact 4x4 energies for t-J (2 holes), Heisenberg, and J1-J2 at J2 = 0.5 (-0.4690973 from our own exact diagonalization).

**Why it worked or failed, if known:** the listed values come from small runs with 400 to 500 multiplets. Wider lattices need more than we ran.

**Worth retrying under other conditions?** Yes: that is Q-19.

**Does it replace anything?** No.

Usage: `python b2.py sq 8x8 0.8 400,1000 0 1` (model, lattice, J2 or J, multiplets, holes, threads). It has no checkpoints. Add them before a long run.

```python
import sys,time,shutil,numpy as np
from pyblock2.driver.core import DMRGDriver,SymmetryTypes
kind=sys.argv[1]; Lx,Ly=map(int,sys.argv[2].split('x')); p=float(sys.argv[3]); Ds=[int(c) for c in sys.argv[4].split(',')]; nh=int(sys.argv[5]) if len(sys.argv)>5 else 0; nt=int(sys.argv[6]) if len(sys.argv)>6 else 1
N=Lx*Ly
def ix(x,y): return x*Ly+(y if x%2==0 else Ly-1-y)
nn=[(ix(x,y),ix(x+a,y+b)) for x in range(Lx) for y in range(Ly) for a,b in((1,0),(0,1)) if x+a<Lx and y+b<Ly]
nnn=[(ix(x,y),ix(x+1,y+b)) for x in range(Lx-1) for y in range(Ly) for b in(1,-1) if 0<=y+b<Ly]
scr='./scr_'+'_'.join(sys.argv[1:4]).replace('.','p')
d=DMRGDriver(scratch=scr,symm_type=SymmetryTypes.SAnySU2,n_threads=nt,stack_mem=int(3e9))
s3=-np.sqrt(3)/2
if 1:
    d.set_symmetry_groups('U1Fermi','SU2','SU2'); Q=d.bw.SX; d.initialize_system(n_sites=N,vacuum=Q(0,0,0),target=Q(N-nh,0,0),hamil_init=False)
    r2=2**.5
    basis=[[(Q(0,0,0),1),(Q(1,1,1),1)]]*N
    ops=[{"":np.eye(2),"C":np.array([[0,0],[1.,0]]),"D":np.array([[0,r2],[0,0.]])}]*N
    d.ghamil=d.get_custom_hamiltonian(basis,ops); b=d.expr_builder()
    if kind=='sq':
        for i,j in nn: b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3)
        for i,j in (nnn if p else []): b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3*p)
    else:
        for i,j in nn:
            b.add_term("(C+D)0",[i,j,j,i],-r2)
            b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3*p)
            b.add_term("((C+D)0+(C+D)0)0",[i,i,j,j],-p/4*2)
mpo=d.get_mpo(b.finalize(adjust_order=True),algo_type=None,iprint=0)
ket=d.get_random_mps(tag="K",bond_dim=Ds[0],nroots=1); t0=time.time()
for k,D in enumerate(Ds):
    n=8 if k==0 else 5
    E=d.dmrg(mpo,ket,n_sweeps=n,bond_dims=[D]*n,noises=[1e-4]*(n-3)+[1e-5,0,0],thrds=[1e-6]*n,tol=1e-8,iprint=0)
    print(kind,sys.argv[2],p,nh,'D(SU2)',D,'E/site %.7f'%(E/N),'cpu_s %.0f wall %.0f'%(time.process_time(),time.time()-t0),flush=True)
shutil.rmtree(scr,ignore_errors=True)
```
