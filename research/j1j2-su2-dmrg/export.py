"""Expand a saved spin-symmetric state (run.py) to S^z tensors in the qmbl-mps format.
python export.py 8x8 0.5 OUT.h5   Each multiplet j becomes its 2j+1 states through Clebsch-Gordan coefficients."""
import sys,os,json,shutil,time,numpy as np,h5py
from math import factorial as F,sqrt
from functools import lru_cache
from pyblock2.driver.core import DMRGDriver,SymmetryTypes
from pyblock2.algebra.io import MPSTools
Lx,Ly=map(int,sys.argv[1].split('x')); J2=float(sys.argv[2]); fout=sys.argv[3]; N=Lx*Ly
src=f'/home/claude/q19/st/{Lx}x{Ly}_{J2}'; scr=f'/home/claude/q19/ex_{Lx}x{Ly}_{J2}'
shutil.rmtree(scr,ignore_errors=True)
st=json.load(open(f'{src}/state.json')); E=st['log'][-1][2]*N*4
d=DMRGDriver(scratch=scr,symm_type=SymmetryTypes.SAnySU2,n_threads=1,stack_mem=int(2e9))
d.set_symmetry_groups('U1Fermi','SU2','SU2'); Q=d.bw.SX; d.initialize_system(n_sites=N,vacuum=Q(0,0,0),target=Q(N,0,0),hamil_init=False)
for f in os.listdir(f'{src}/ck'): shutil.copy(f'{src}/ck/{f}',scr)
ket=d.load_mps('K',nroots=1)
ket=d.adjust_mps(ket,dot=1)[0]; d.align_mps_center(ket,ref=N-1)
def ix(x,y): return x*Ly+(y if x%2==0 else Ly-1-y)
nn=[(ix(x,y),ix(x+a,y+b)) for x in range(Lx) for y in range(Ly) for a,b in((1,0),(0,1)) if x+a<Lx and y+b<Ly]
nnn=[(ix(x,y),ix(x+1,y+b)) for x in range(Lx-1) for y in range(Ly) for b in(1,-1) if 0<=y+b<Ly]
basis=[[(Q(0,0,0),1),(Q(1,1,1),1)]]*N; r2=2**.5; s3=-np.sqrt(3)/2
ops=[{"":np.eye(2),"C":np.array([[0,0],[1.,0]]),"D":np.array([[0,r2],[0,0.]])}]*N
d.ghamil=d.get_custom_hamiltonian(basis,ops); b=d.expr_builder()
for i,j in nn: b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3)
if J2:
    for i,j in nnn: b.add_term("((C+D)2+(C+D)2)0",[i,i,j,j],s3*J2)
mpo=d.get_mpo(b.finalize(adjust_order=True),algo_type=None,iprint=0)
E=4*d.expectation(ket,mpo,ket)/d.expectation(ket,d.get_identity_mpo(),ket)
print('S.S per site after the last truncation',E/4/N,'last sweep',st['log'][-1][2],flush=True)
py=MPSTools.from_block2(ket)
def two(q):          # (n, 2j) of a label, read from its printed form
    return int(q.n),int(q.twos)
@lru_cache(None)
def cg(j1,m1,m2,J):   # <j1 m1; 1/2 m2 | J m1+m2>, doubled arguments
    M=m1+m2
    if abs(M)>J: return 0.
    a=j1/2; m=M/2
    if J==j1+1: return sqrt((a+.5+(m if m2>0 else -m))/(2*a+1))
    return (-1 if m2>0 else 1)*sqrt((a+.5+(-m if m2>0 else m))/(2*a+1))
order=[ (k//Ly)*Ly+(k%Ly if (k//Ly)%2==0 else Ly-1-k%Ly) for k in range(N)]
t0=time.time(); left={(0,0):(0,1)}; chil=1; tmp=fout+'.tmp'; dims=[]
with h5py.File(tmp,'w') as h:
    h.attrs.update(format='qmbl-mps',format_version=1,local_basis='spin-half',n_sites=N,instance_id=f'J1J2/square_{N}_O_{J2:g}',energy=E,producer='block2 (SU(2) DMRG), expanded with Clebsch-Gordan coefficients')
    h['site_order']=np.array(order,dtype=np.int64); g=h.create_group('tensors')
    for k,T in enumerate(py.tensors):
        blk=[]
        for b in T.blocks:
            q=[two(x) for x in b.q_labels]; r=np.asarray(b.reduced)
            if k==0: r=r.reshape(1,*r.shape); q=[(0,0)]+q
            elif k==N-1: r=r.reshape(*r.shape,1); q=q+[(N,0)]
            assert q[1]==(1,1); blk.append((q[0],q[2],r[:,0,:]))
        sizes={}
        for a,c,r in blk: assert sizes.setdefault(c,r.shape[1])==r.shape[1]
        right={}; o=0
        for c in sorted(sizes): right[c]=(o,sizes[c]); o+=sizes[c]*(c[1]+1)
        A=np.zeros((chil,2,o))
        for a,c,r in blk:
            la,na=left[a]; lc,nc=right[c]; assert r.shape==(na,nc),(k,a,c,r.shape)
            for u,m1 in enumerate(range(-a[1],a[1]+1,2)):
                for s,m2 in ((0,1),(1,-1)):
                    v=cg(a[1],m1,m2,c[1])
                    if v: A[la+u*na:la+(u+1)*na,s,lc+((m1+m2+c[1])//2)*nc:lc+((m1+m2+c[1])//2+1)*nc]=v*r
        g.create_dataset(str(k),data=A,chunks=(min(256,A.shape[0]),2,min(256,A.shape[2])),compression='gzip',compression_opts=4,shuffle=True)
        dims.append(o); left,chil=right,o
os.replace(tmp,fout); shutil.rmtree(scr)
print('bond dimensions, largest',max(dims),'multiplets',st['log'][-1][0],f'{os.path.getsize(fout)/1e6:.1f} MB, {time.time()-t0:.0f} s')
