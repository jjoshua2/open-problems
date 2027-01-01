"""Four real 0/pi translation + spin-inversion sectors, no other momenta."""
import numpy as np, scipy.sparse as sp,sys,time
from scipy.sparse.linalg import eigsh,cg,LinearOperator
start=time.process_time()
raw=np.fromfile('/tmp/o26.bin',np.int32).reshape(-1,108)
N=26
def matrices(s):
    ok=np.flatnonzero(raw[:,2]&(1<<s))
    nodes=np.full(len(raw),-1,np.int32);nodes[ok]=np.arange(len(ok))
    assert raw[ok,1].sum()<=10400600
    def block(r):
        src=raw[ok,4+26*r:30+26*r]
        dg=6.5-.5*np.sum(src!=-1,axis=1)
        x,y=np.nonzero(src>=0)
        v=src[x,y]
        w=nodes[v>>6];good=w>=0
        val=(.5-(((s&1)*v+(s>>1)*(v>>1))&1))*np.sqrt(raw[ok[x],1]/raw[v>>6,1])
        T=sp.csr_matrix((val[good],(x[good],w[good])),shape=(len(ok),)*2)+sp.diags(dg)
        assert abs(T-T.T).max()<1.e-12
        return T
    x=block(0);y=block(1)
    return ok,x+y,block(2)+block(3),(x-y)/(2*N)
def eig(A,k=2):
    w,u=eigsh(A,k=k,which='SA',v0=np.random.default_rng(718).normal(size=A.shape[0]),tol=1.e-10,ncv=26)
    r=np.linalg.norm(A@u-u*w,axis=0)
    assert max(r)<1.e-7
    return w,u,r
if sys.argv[1]=='scan':
    for s in (3,1,2,0):
        ix,H,V,D=matrices(s)
        for j in (.4,.5,.6):
            w,u,r=eig(H+j*V)
            print(s,j,*w,*r,time.process_time()-start,flush=True)
            np.save('/tmp/q26-%d-%.1f.npy'%(s,j),u)
        del ix,H,V,D
else:
    import collections
    vals=collections.defaultdict(list)
    for line in open('sectors.log'):
        s,j,E,B,*_=map(float,line.split());vals[j].extend([(E,int(s),0),(B,int(s),1)])
    assert len(vals)==3 and all(len(ls)==8 for ls in vals.values())
    for j,ls in vals.items():
        (E,s,_),(E1,t,k)=sorted(ls)[:2]
        u=np.load('/tmp/q26-%d-%.1f.npy'%(s,j))[:,0]
        v=np.load('/tmp/q26-%d-%.1f.npy'%(t,j))[:,k]
        idx,H,V,D=matrices(s)
        a=D@u; m=np.zeros(len(raw)); m[idx]=raw[idx,3]*u/N
        assert abs(u@a)<1e-7
        del H,V,D
        chi=[]
        for f in [s^3,s]:
            ix,H,V,D=matrices(f)
            A=H+j*V-sp.eye(len(ix))*E
            y=a if f==s else m[ix]
            if f!=s:assert abs(y@y-m@m)<1e-12
            op=LinearOperator(A.shape,matvec=lambda z:A@z+(u*(u@z) if f==s else 0),dtype=float)
            x,code=cg(op,y,rtol=1e-9,maxiter=700)
            chi.append(2*N*y@x)
            print(j,E,E1,s,t,'MD sector',f,'chi',chi[-1],'first',(y@v)**2/(y@y) if t==f else 0.,'resid',np.linalg.norm(op@x-y),'code',code,'cpu',time.process_time()-start,flush=True)
            assert not code
            del H,V,D,A,op
        print('ratio',chi[1]/chi[0],flush=True)
