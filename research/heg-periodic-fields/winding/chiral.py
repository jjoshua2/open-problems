"""Correlated real and imaginary trials of a complex spiral. Include Im(H psi / psi)."""
from bridge_wc import *
from three import Trial108,L
def parts(k):
    z=load(k);m=Trial108('spiral',np.array(z['p']))
    y=bank(k);x=y[:,:,7:].reshape(-1,216);sh=y.shape[:2]
    K=5.e5/108/32**2
    v=m.ev(x).reshape(*sh,221)
    assert abs(np.exp(1j*y[:,:,1])-np.exp(1j*v[:,:,2])).max()<1.e-6
    assert abs(-K*(v[:,:,1]+(v[:,:,3:219]**2).sum(2))-y[:,:,2]).max()<1.e-5
    E=y[:,:,5];im=-K*v[:,:,219];P=leave(E)
    np.savez(cache/('chiral'+k+'.npz'),phase=v[:,:,2],imag=im)
    def at(theta):
        a=np.cos(v[:,:,2]-theta);b=np.sin(v[:,:,2]-theta)
        ra=leave(a*a*E-a*b*im);rb=leave(b*b*E+a*b*im)
        A=leave(a*a);B=leave(b*b)
        assert max(abs(P-ra-rb))<1.e-7
        return dict(real=err(ra/A),imag=err(rb/B),realGain=err(P-ra/A),imagGain=err(P-rb/B),
           fraction=err(A),ess=(a*a).mean()**2/(a**4).mean(),trace=max(abs(P-ra-rb)))
    info=dict(E=err(P),im=err(leave(im)),phase=err(leave(K*v[:,:,220])),raw=at(0),rotated=at(np.pi/4))
    print(k,info,flush=True);store('split'+k,info)
def slope(k):
    z=load(k);p=np.array(z['p']);y=bank(k);e=y[:,:,5];n=e.size;cut=n//2
    x=np.ascontiguousarray(y[:,:,7:]);K=5.e5/108/32**2
    # Restrict the same 16-parameter pair refit as spinsector/repair.py to one linear equality.
    R=np.array([.85,1.2,1.6,2.15,2.65,3.04,4.1,5.5,7.58])
    g=-20*np.maximum(1-1/R,0)**3/R**2;f=np.r_[np.zeros(8),-2*g[1:]]
    h=32*(1-1/3)*(1-1/1.3)**5-2*g@p[10:19]
    Z=np.empty((n,16,217));temp=np.empty((n,3,217))
    for i in range(8):
        v=np.zeros_like(p);v[i+2]=v[i+11]=1.
        tr.slope(108,n,54,L.ctypes.data,v.ctypes.data,x.ctypes.data,temp.ctypes.data)
        Z[:,i]=temp[:,1];Z[:,i+8]=temp[:,2]
    a=Z[:cut,:,0];b=(a-a.mean(0)).T@e.ravel()[:cut]/cut
    d=Z[:cut,:,1:];G=K*(d@d.transpose(0,2,1)).mean(0)
    M=G+.015*np.diag(G.diagonal())
    u=-np.linalg.solve(M,b);u*=min(.9,.35/max(1.e-8,np.std(a@u)))
    v=np.linalg.solve(M,f)/(f@np.linalg.solve(M,f))
    def score(t):
        a=t@Z[cut:];w=np.exp(2*(a[:,0]-a[:,0].mean())).reshape(len(y)//2,-1)
        ev=e[len(y)//2:];d=K*(a[:,1:]**2).sum(1).reshape(w.shape)
        E=leave(w*(ev+d))/leave(w)
        return E,dict(step=t,slope=h+f@t,gain=err(leave(ev)-E),ess=w.mean()**2/(w*w).mean())
    E0,s0=score(u);E1,s1=score(u-(h+f@u)*v)
    out=dict(old=h,free=s0,equal=s1,saving=err(E0-E1))
    print(k,'match',h,s0['slope'],out['saving'],s1['ess'],flush=True);store('slope'+k,out)
if __name__=='__main__':
    for k in sys.argv[1:]:
        if 'spiral' in k:parts(k)
        slope(k)
