from color import *
import ctypes as ct
lib=ct.CDLL('./origins/cubic.so')
lib.chart.argtypes=[ct.c_int,ct.c_int,ct.c_double]+4*[ct.c_void_p];lib.chart.restype=None
def run(r,count=8192):
    x,L,u,T,B,om=configurations(count,r);n=len(x)
    assert n==54
    T=np.ascontiguousarray(T)
    def apply(x,z):
        x=np.ascontiguousarray(x,dtype=float);z=np.ascontiguousarray(z,dtype=float)
        y=np.empty((len(x),2+3*n))
        lib.chart(n,len(x),L[0,0],x.ctypes.data,z.ctypes.data,T.ctypes.data,y.ctypes.data)
        return y
    zpe=om.sum()/(2*n);mad=-.895929255681764
    A=(B*np.exp(-.47*om))@B.T;U=u.reshape(count,-1)
    a=-4*np.sqrt(r)/3
    # A ^3 tensor contraction equals evaluation of the cubic on A u.
    phi=U@A;X=x.reshape(-1)
    d=np.random.default_rng(1104).normal(size=n*3);d/=np.linalg.norm(d)
    def evalone(h):return apply(X[None],(U[:1]+h*d)@A)[0]
    ref=evalone(0);err=abs((evalone(.0001)[1]-evalone(-.0001)[1])/.0002-ref[2:]@A@d)
    assert err<1e-8 and abs(ref[0]/n-mad)<1e-10
    # Directional third derivative of the actual periodic potential.
    def tv(h):return apply(X[None]+h*phi[:1],phi[:1])[0,0]
    def check(h):return (tv(2*h)-tv(-2*h)-2*(tv(h)-tv(-h)))/(12*h**3)
    cubic_err=abs((4*check(.04)-check(.08))/3-ref[1])
    assert cubic_err<1e-5,cubic_err
    Y=apply(X+U,phi);Z=apply(X-U,-phi)
    H=.5*((U@B*om)**2).sum(1)
    E0=1e6*(mad/r+zpe/r**1.5)
    E=E0+1.e6*(np.stack([Y[:,0],Z[:,0]])-n*mad-H)/(n*r)
    v=a*Y[:,1];Q=a*a*5.e5/n/r**2*np.sum((Y[:,2:]@A)**2,1)
    def av(x):return leave(x.reshape(64,-1).mean(1))
    g=av((E[0]-E[1])*v/2);M=av(Q)+2*(av(E.mean(0)*v*v)-av(E.mean(0))*av(v*v))
    ans=dict(N=n,r=r,draws=count,error=err,cubicError=cubic_err,harmonic=E0,gaussian=jk(av(E.mean(0))),
             g=jk(g),step=jk(-g/M),vstd=v.std(),firstOrder=jk(av(Q)*r**2/1e6))
    for t in [.25,.50,.75,1.,1.25]:
        W=np.exp(2*np.arcsinh(t*np.stack([v,-v])))
        C=E+(t*t*Q)/(1+t*t*v*v)
        z=av((W*C).mean(0))/av(W.mean(0))
        ans[str(t)]=dict(energy=jk(z),gain=jk(av(E.mean(0))-z),ess=W.mean()**2/np.mean(W**2),peak=W.max()/W.mean())
    print(r,ans,flush=True)
    return ans
if __name__=='__main__':
    table={}
    for r in [90,120]:
        table[r]=run(r)
        (dest/'trial.json').write_text(json.dumps(table,indent=1))
