"""One- and two-term cubic filters on shared antithetic Gaussian samples, including finite-R gates."""
from filters import *
import ctypes as ct
I=ct.c_int;V=ct.c_void_p;D=ct.c_double
lib=ct.CDLL('./lattice/anharmonic.so')
lib.potential.argtypes=[I,I,I,D,V,V];lib.chart.argtypes=[I,I,I,V,V,V];lib.chart.restype=lib.potential.restype=None
lib.control.argtypes=[I,I,V,V];lib.control.restype=None
def control(x):
    x=np.ascontiguousarray(x);m,n,d=x.shape;assert d==2
    y=np.empty((m,n*d+1))
    lib.control(n,m,x.ctypes.data,y.ctypes.data);return y
def potential(x,b=4.25):
    x=np.ascontiguousarray(x);m,n,d=x.shape;y=np.empty(m)
    lib.potential(d,n,m,b,x.ctypes.data,y.ctypes.data);return y
def normal(d,m):
    x,L,k,w,A,T,U,phase,P,om,G=modes(d,m);n=len(x)
    key=np.rint(x@np.linalg.inv(L)*(2*m)).astype(int)
    ids={tuple(v):i for i,v in enumerate(key)}
    index=np.array([[ids[tuple(z)] for z in (key-a)%(2*m)] for a in key])
    H=-A[index];H[np.arange(n),np.arange(n)]=A.sum(0)
    eig,B=np.linalg.eigh(H.transpose(0,2,1,3).reshape(n*d,n*d));B=B[:,d:]
    return x,L,np.ascontiguousarray(T[index.T]),B,np.sqrt(eig[d:])
def cubic(d,T,Z):
    m,h=Z.shape;z=np.ascontiguousarray(Z);y=np.empty((m,1+h))
    lib.chart(d,h//d,m,z.ctypes.data,T.ctypes.data,y.ctypes.data)
    return y
def av(q):
    a=np.asarray(q).reshape(64,-1).mean(1)
    return np.r_[a.mean(),(a.sum()-a)/63]
def jk(q):return [q[0],q[1:].std()*np.sqrt(63)]
def run(d,m,rs,count=16384):
    x,L,T,B,o=normal(d,m);n=len(x)
    mad=potential(x[None])[0]/n;seed=35200000+n
    assert abs(mad-(-.89592925568 if d==3 else -1.1061025867))<2e-9,mad
    U=np.random.default_rng(seed).normal(size=(count,n*d-d))@(B/np.sqrt(2*o)).T
    H=.5*((U@B*o)**2).sum(1)
    pos=x+U[:12].reshape(-1,n,d)*.4
    err=max(abs(potential(pos)-potential(pos,4.78)))
    assert err<1e-9,err
    a=choices(d,o.max());opt=next(row['filters']['opt2'] for row in json.load(open(dest/'filters.json')) if row['n']==n and row['d']==d)
    a['optimal']=opt['time'],opt['weight']
    values={}
    for name in ['one','gem','optimal']:
        Y=np.zeros((count,1+n*d))
        for t,c in zip(*a[name]):
            A=(B*np.exp(-t*o))@B.T;z=cubic(d,T,U@A)
            z[:,1:]=z[:,1:]@A;Y-=c*z
        values[name]=Y
    table=dict(mad=mad,splitError=err,n=n,d=d,seed=seed,count=count,data={})
    for r in rs:
        u=U.reshape(-1,n,d)*r**(-.25)
        E0=1e6*(mad/r+o.sum()/(2*n*r**1.5))
        E=np.stack([E0+1e6*(potential(x+s*u)-n*mad-H/np.sqrt(r))/(n*r) for s in [1,-1]])
        if d==2:
            Z=np.stack([control(x+s*u) for s in [1,-1]])
            g0=-(U@B*o)@B.T*r**.25
            E-=1e6/(n*r)*(Z[:,:,0]+(Z[:,:,1:]*np.stack([g0,-g0])).sum(2))
        ref=av(E.mean(0));out=dict(harmonic=E0,gaussian=jk(ref));base=None
        for key,Y in values.items():
            f=Y[:,0]*r**(-.25);q=5e5/(n*r**2)*(Y[:,1:]**2).sum(1)
            v=np.stack([f,-f]);W=np.exp(2*np.arcsinh(v))
            cross=(1e6/(n*r))*np.sum(Z[:,:,1:]*Y[None,:,1:],axis=2) if d==2 else 0.
            En=av((W*(E+q/(1+v*v)-cross/np.sqrt(1+v*v))).mean(0))/av(W.mean(0))
            if base is None:base=En
            out[key]=dict(energy=jk(En),gain=jk(ref-En),overOne=jk(base-En),ess=W.mean()**2/np.mean(W**2),
                          peak=W.max()/W.mean(),v2=np.mean(f*f))
        print(d,n,r,'one',out['one']['energy'],'K2 gain',out['gem']['overOne'],out['optimal']['overOne'],flush=True)
        table['data'][r]=out;(dest/f'matched{n}.json').write_text(json.dumps(table,indent=1))
if __name__=='__main__':
    run(2,8,[30,37,40,34]);run(3,3,[90,120,140,100])
