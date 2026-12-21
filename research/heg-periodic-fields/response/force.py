"""Resolve the half-slope into the distinct Jastrow triples and the remaining Hamiltonian."""
from shape import radial,design
from features import *
from directrun import system
from itertools import product
lib=ct.CDLL('./response/source.so')
lib.sources.argtypes=[I,I,D,I,V,I,V,I,V,V];lib.sources.restype=None
def analyze(key,r):
    y=bank(key)[:,::2];d,n,t=geom(y);K=5e5/n/r**2
    s,p,ev,_=system(key,np.r_[np.zeros(21),1.,1.])
    wave=[]
    if not t:
        modes=sorted([v for v in product(range(-4,5),repeat=d) if v>(0,)*d and np.dot(v,v)<=(14 if d==3 else 13)],key=lambda v:np.dot(v,v))
        levels=sorted(set(np.dot(v,v) for v in modes))
        for v in modes:
            j=levels.index(np.dot(v,v))
            wave.append([*v,p[41+j] if d==3 else p[32+j],p[54+j] if d==3 else 0])
    wave=np.array(wave,float)
    def src(x):
        x=np.ascontiguousarray(x.reshape(-1,n*d));q=np.empty((len(x),n*d+4))
        lib.sources(d,n,r,t,p.ctypes.data,len(x),x.ctypes.data,len(wave),wave.ctypes.data,q.ctypes.data)
        return q
    x=y[0,0,7:];u=src(x)[0]
    def fd(h):
        a,b=np.split(src(x+np.r_[np.eye(n*d),-np.eye(n*d)]*h),2)
        f=(a-b)/(2*h);return np.r_[f[:,0]-u[4:],np.trace(f[:,4:])-u[1]]
    chk=(4*fd(.0000125)-fd(.000025))/3
    print(key,"fd",max(abs(chk[:-1])),chk[-1]);assert np.max(abs(chk))<1e-4
    step=np.array(read('predict'+key)['pure']['step'][:13])/(r/(d+1))
    outv=[]
    for i in range(len(y)):
        row=y[i];x=row[:,7:]
        U=src(x);A=ev(x)
        np.testing.assert_allclose(A[:,0],row[:,0],atol=1.e-6,rtol=0)
        Z=step@radial(x,d,n,t,[(3,3)])
        if d==3 or not t:V=row[:,4]*1e6/n/r
        else:V=row[:,4]
        pair=-K*(U[:,1]+U[:,2]);triple=-K*(U[:,3]-U[:,2])
        mix=-2*K*((A[:,3:]-U[:,4:])*U[:,4:]).sum(1)
        det=row[:,5]-V-mix-triple-pair
        outv.append(np.column_stack([Z[:,0],K*(Z[:,1:]**2).sum(1),V,pair,triple,mix,det,row[:,5]]))
    z=np.stack(outv);F=z[:,:,0];Q=leave(z[:,:,1])
    def estimate(v):return err(-(leave(v*F)-leave(v)*leave(F))/Q)
    a={k:estimate(z[:,:,i+2]) for i,k in enumerate(['potential','radial','triple','mixed','determinant','total'])}
    a['radialAndV']=estimate(z[:,:,2]+z[:,:,3]);a['fd']=[max(abs(chk[:-1])),chk[-1]]
    print(key,[(k,np.round(v,3).tolist()) for k,v in a.items()],flush=True)
    dump('force'+key,a)
if __name__=='__main__':
    for a in sys.argv[1:]:
        k,r=a.split(':');analyze(k,int(r))
