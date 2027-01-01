"""Check the other momentum sectors. Representatives under multiplication by -5."""
import numpy as np,scipy.sparse as sp,time,sys
from scipy.sparse.linalg import eigsh
raw=np.fromfile('/tmp/o26.bin',np.int32).reshape(-1,108)
assert set(raw[:,1])=={2,26,52}
start=time.process_time()
def run(k,f):
    s=2*(k%2)+f
    # Period 2 only admits 0 and pi. Orbit size 26 has T^13 times inversion.
    ok=np.flatnonzero((raw[:,1]>2)&((raw[:,2]&(1<<s))>0))
    remap=np.full(len(raw),-1,np.int32);remap[ok]=np.arange(len(ok))
    phase=np.exp((2j*np.pi*k/26)*np.arange(26))
    def block(r):
        src=raw[ok,4+26*r:30+26*r]
        dg=6.5-.5*np.sum(src!=-1,axis=1)
        x,y=np.nonzero(src>=0)
        v=src[x,y];w=remap[v>>6];good=w>=0
        val=(.5-((f*v)&1))*phase[(v>>1)&31]*np.sqrt(raw[ok[x],1]/raw[v>>6,1])
        return sp.csr_matrix((val[good],(x[good],w[good])),shape=(len(ok),)*2)+sp.diags(dg)
    H=block(0)+block(1);V=block(2)+block(3)
    for A in (H,V):
        assert abs(A-A.getH()).max()<1.e-12
    for j in [.4,.5,.6]:
        A=H+j*V
        e,u=eigsh(A,k=1,which='SA',tol=1e-8,v0=np.random.default_rng(373).normal(size=A.shape[0]))
        r=np.linalg.norm(A@u-e*u)
        print(k,f,len(ok),j,e[0],r,time.process_time()-start,flush=True)
        assert r<3e-7
for k in (1,2,3,4,7,8):run(k,int(sys.argv[1]))
