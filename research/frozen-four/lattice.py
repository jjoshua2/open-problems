"""Run one isolated source per process. Energies per site."""
from pyblock2.driver.core import DMRGDriver, SymmetryTypes
import numpy as np, tempfile, sys, json, time
start=time.time()
job=sys.argv[1]
cases={'chain':(24,1,20,7.5,[8]),'P':(32,4,28,7.5,[8]),'PO':(32,4,28,7.5,[8]),
       'a':(100,1,0,.15,[.1,.2]),'b':(100,1,0,.35,[.3,.4]),
       'c':(100,1,0,.55,[.6]),'square':(64,8,0,.49,[.45,.48,.5,.52,.55]),
       'dimer':(2,1,0,0,[0]),'pair':(2,1,2,7.5,[8])}
N,W,ne,source,targets=cases[job]
tmp=tempfile.TemporaryDirectory()
drv=DMRGDriver(scratch=tmp.name,symm_type=SymmetryTypes.SU2,n_threads=1,stack_mem=260_000_000)
drv.bw.b.Random.rand_seed(431)
drv.initialize_system(n_sites=N,n_elec=ne,spin=0,heis_twos=-1 if ne else 1)
def graph():
    edges=set()
    for i in range(N):
        x,y=divmod(i,W)
        for dx,dy,k in ([(1,0,1),(2,0,2)] if W==1 else [(1,0,1),(0,1,1),(1,1,2),(1,-1,2)]):
            if ne and k==2: continue
            if x+dx>=N//W and job in ('chain','PO','pair'): continue
            j=((x+dx)%(N//W))*W+(y+dy)%W
            if i!=j: edges.add((min(i,j),max(i,j),k))
    return sorted(edges)
edges=graph()
assert len(edges)==dict(chain=23,P=64,PO=60,a=200,b=200,c=200,square=256,dimer=1,pair=1)[job]
def mpo(t):
    if ne:
        h=np.zeros((N,N))
        for i,j,k in edges: h[i,j]=h[j,i]=-1.
        g=np.zeros((N,)*4)
        for i in range(N): g[i,i,i,i]=t
        return drv.get_qc_mpo(h,g,iprint=0)
    expr=drv.expr_builder()
    for i,j,k in edges: expr.add_term('(T+T)0',[i,j],-np.sqrt(3.)*0.5*(1 if k==1 else t))
    return drv.get_mpo(expr.finalize(adjust_order=False))
H=mpo(source)
psi=drv.get_random_mps(tag='SRC',bond_dim=24)
D=160 if N<100 else 96
eng=drv.dmrg(H,psi,n_sweeps=10,bond_dims=[24,48,64,80,D,D,D,D,D,D],noises=[1e-4]*3+[1e-5]*2+[1e-6]*2+[0]*3,thrds=[1e-8]*4+[1e-10]*6,tol=0,iprint=0)
def measure(h): return drv.expectation(psi,h,psi)/N
e0=measure(H)
norm=drv.expectation(psi,drv.get_identity_mpo(),psi)
assert abs(norm-1)<1e-7,(norm,eng)
if N==2: assert abs(2*e0-((source-np.sqrt(source**2+16))/2 if ne else -.75))<1e-8,e0
prefix={'chain':'Hubbard/chain_24_O_10_','P':'Hubbard/rectangular-4x8_32_P_14_','PO':'Hubbard/rectangular-4x8_32_PO_14_','square':'J1J2/square_64_P_'}.get(job,'J1J2/chain_100_P_')
for t in targets:
    e=measure(mpo(t))
    replay=measure(H)
    assert abs(replay-e0)<1e-8
    print(json.dumps(dict(id=prefix+str(t) if N>2 else job,source=source,sourceEnergy=e0,norm=norm,replay=replay,E=e,seconds=time.time()-start)),flush=True)
