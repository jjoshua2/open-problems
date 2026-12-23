"""Spin-symmetric DMRG for open J1-J2 squares, saved after every sweep and resumable.
python run.py 8x8 0.5 400:6,1000:8 THREADS   (multiplets:sweeps; S.S energies per site)"""
import sys,os,time,json,shutil,numpy as np
from pyblock2.driver.core import DMRGDriver,SymmetryTypes
Lx,Ly=map(int,sys.argv[1].split('x')); J2=float(sys.argv[2]); sch=[tuple(map(int,c.split(':'))) for c in sys.argv[3].split(',')]; nt=int(sys.argv[4])
root='/home/claude/q19/st'; name=f'{Lx}x{Ly}_{J2}'; out=f'{root}/{name}'; dur=f'/mnt/project-files/q19/{name}'
os.makedirs(out,exist_ok=True); os.makedirs(dur,exist_ok=True)
N=Lx*Ly
def ix(x,y): return x*Ly+(y if x%2==0 else Ly-1-y)
nn=[(ix(x,y),ix(x+a,y+b)) for x in range(Lx) for y in range(Ly) for a,b in((1,0),(0,1)) if x+a<Lx and y+b<Ly]
nnn=[(ix(x,y),ix(x+1,y+b)) for x in range(Lx-1) for y in range(Ly) for b in(1,-1) if 0<=y+b<Ly]
d=DMRGDriver(scratch=f'/home/claude/q19/scr_{name}',symm_type=SymmetryTypes.SAnySU2,n_threads=nt,stack_mem=int(4e9))
d.set_symmetry_groups('U1Fermi','SU2','SU2'); Q=d.bw.SX; d.initialize_system(n_sites=N,vacuum=Q(0,0,0),target=Q(N,0,0),hamil_init=False)
basis=[[(Q(0,0,0),1),(Q(1,1,1),1)]]*N; r2=2**.5; s3=-np.sqrt(3)/2
ops=[{"":np.eye(2),"C":np.array([[0,0],[1.,0]]),"D":np.array([[0,r2],[0,0.]])}]*N
d.ghamil=d.get_custom_hamiltonian(basis,ops); b=d.expr_builder()
for i,j in nn: b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3)
if J2:
    for i,j in nnn: b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3*J2)
mpo=d.get_mpo(b.finalize(adjust_order=True),algo_type=None,iprint=0)
steps=[(D,k<n-3 and i<len(sch)-1 or k<2) for i,(D,n) in enumerate(sch) for k in range(n)]   # (multiplets, noisy?)
stf=f'{out}/state.json'; src=out if os.path.exists(stf) else dur
if os.path.exists(f'{src}/state.json'):
    st=json.load(open(f'{src}/state.json')); d.mps_dir_load=None
    for f in os.listdir(f'{src}/ck'): shutil.copy(f'{src}/ck/{f}',d.scratch)
    ket=d.load_mps('K',nroots=1); print('resumed at',st['done'],flush=True)
else:
    st={'done':0,'log':[]}; ket=d.get_random_mps(tag='K',bond_dim=sch[0][0],nroots=1)
def save():
    t=f'{out}/ck.new'; shutil.rmtree(t,ignore_errors=True); os.makedirs(t)
    ket.save_data(); ket.info.save_data(f'{d.scratch}/K-mps_info.bin')
    for f in os.listdir(d.scratch):
        if '.MPS.' in f or 'K-mps_info' in f or '.MPS.INFO.' in f: shutil.copy(f'{d.scratch}/{f}',t)
    shutil.rmtree(f'{out}/ck.old',ignore_errors=True)
    if os.path.exists(f'{out}/ck'): os.rename(f'{out}/ck',f'{out}/ck.old')
    os.rename(t,f'{out}/ck'); json.dump(st,open(stf+'.n','w')); os.replace(stf+'.n',stf)
while st['done']<len(steps):
    k=st['done']; D,noisy=steps[k]; t=time.time(); c=time.process_time()
    E=d.dmrg(mpo,ket,n_sweeps=1,bond_dims=[D],noises=[(1e-4 if k%2==0 or k<4 else 1e-5) if noisy else 0],thrds=[1e-7 if not noisy else 1e-6],tol=0,iprint=0)
    E=float(np.ravel(E)[0]); dw=float(np.max(d._dmrg.discarded_weights[-1]))
    st['done']+=1; st['log'].append([D,noisy,E/N,dw,round(time.time()-t),round(time.process_time()-c)]); save()
    print(name,k+1,D,'noise' if noisy else '',f'{E/N:.9f} dw={dw:.2e} wall={time.time()-t:.0f}',flush=True)
print('DONE',flush=True)
