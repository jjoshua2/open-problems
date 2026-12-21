"""A cheap source predictor with the determinant kinetic residual omitted."""
from features import *
from shape import schur,solve3,radial,design
from directrun import system
from itertools import product
def parts(key,r):
    y=bank(key);d,n,t=geom(y)
    s,p,ev,_=system(key,np.r_[np.zeros(21),1.,1.])
    wave=[]
    if not t:
        modes=sorted([v for v in product(range(-4,5),repeat=d) if v>(0,)*d and np.dot(v,v)<=(14 if d==3 else 13)],key=lambda v:np.dot(v,v))
        levels=sorted(set(np.dot(v,v) for v in modes))
        for v in modes:
            j=levels.index(np.dot(v,v));wave.append([*v,p[41+j] if d==3 else p[32+j],p[54+j] if d==3 else 0])
    wave=np.array(wave,float)
    lib=ct.CDLL('./response/source.so')
    lib.sources.argtypes=[I,I,D,I,V,I,V,I,V,V];lib.sources.restype=None
    def src(x):
        x=np.ascontiguousarray(x.reshape(-1,n*d));q=np.empty((len(x),n*d+4))
        lib.sources(d,n,r,t,p.ctypes.data,len(x),x.ctypes.data,len(wave),wave.ctypes.data,q.ctypes.data)
        return q
    return y,src
def analyze(key,r):
    y,src=parts(key,r);d,n,t=geom(y);K=5e5/n/r**2
    v=[];alpha=.006
    for row in y:
        a=row[::2];U=src(a[:,7:]);z=radial(a[:,7:],d,n,t,[(3,3)])
        g=z[:,:,1:];f=z[:,:,0];G=K*(g@g.transpose(0,2,1)).mean(0)
        V=a[:,4]*(1 if t else 1e6/n/r)
        # No wavefunction or Hamiltonian responses of the determinant enter these two estimators.
        proxy=V-K*(U[:,1]+U[:,3])
        ibp=V+K*U[:,3]
        cross=K*(g@U[:,4:,None]).mean(0).ravel()
        e=np.stack([a[:,5],proxy,ibp,-K*(U[:,3]-U[:,2])],axis=1)
        b=e.T@f/len(e);b[2]+=cross
        v.append((G,b,e.mean(0),f.mean(0)))
    G,b,E,F=map(np.stack,zip(*v))
    def get(ids):
        g=G[ids].mean(0);B=b[ids].mean(0)-np.outer(E[ids].mean(0),F[ids].mean(0))
        h=[];T=schur(B[0],g,alpha)[1]+alpha*g[10:,10:]
        for q in B:
            a,_=schur(q,g,alpha)
            score,zero,strength=solve3(a,T)
            X=design(2/(d+1));fix=-(a@X)/(X@T@X)
            t=design(zero)*strength;h.append([zero,strength,fix,t])
        a=schur(B[0],g,alpha)[0]
        return np.array([[z,j,k,-(2*a@t+t@T@t)] for z,j,k,t in h])
    ids=np.arange(len(y));w=get(ids);s=np.stack([get(ids[ids!=i]) for i in ids]).std(0)*np.sqrt(len(ids)-1)
    print(key,np.round(w,3).tolist(),np.round(s[:,2],2).tolist(),flush=True)
    dump('reduced'+key,dict(estimator=['full','scalar','ibp','triples'],fields=['a','lambda','fixedShapeLambda','fullScore'],value=w.tolist(),se=s.tolist()))
if __name__=='__main__':
    for item in sys.argv[1:]:
        tag,r=item.split(':');analyze(tag,int(r))
