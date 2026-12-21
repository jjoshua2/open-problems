"""Implicit stationarity along a scaled density path. No target-density data enter a source derivative."""
from stationary import *
from beyond import params,prediction
def run(tag):
    if tag.startswith('extL'):r=int(tag.split('_')[-1]);t0=prediction(r,'L')
    else:r=int(tag.split('_')[-1]);t0=0.
    y=np.load(cache/(tag+'.npy'));n=(y.shape[-1]-7)//2
    h=y.shape[:2];x=np.ascontiguousarray(y[:,:,7:].reshape(-1,2*n))
    K=5.e5/n/r**2
    def evals(v):
        p=params(n,v,t0);a=np.empty((len(x),6+2*n))
        targets.native.sample(2,n,n//2,v,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,a.ctypes.data,None,None)
        a[:,5]*=(v/r)**2
        return a
    E=y[:,:,5];V=1e6*y[:,:,4]/(n*r*r)
    def basis(c,w):
        A=np.empty((len(x),1+2*n));lib.basis(n,len(x),c,x.ctypes.data,w.ctypes.data,A.ctypes.data)
        return A[:,0].reshape(h),A[:,1:]
    F,g=basis(pt.C,pt.W);F-=F.mean()
    Q=K*(g*g).sum(1).reshape(h)
    def roots(dl,e):
        t=np.zeros((h[0]+1,1,1))
        for it in range(15):
            u=dl+t*F
            w=np.exp(2*(u-u.max((1,2),keepdims=True)))
            w[np.arange(1,len(E)+1),np.arange(len(E))]=0
            w/=w.sum((1,2),keepdims=True)
            def av(a):return (w*a).sum((1,2),keepdims=True)
            f=F-av(F);z=e+t*t*Q;Z=z-av(z)
            b=av(f*Z+t*Q);m=av(Q+4*t*Q*f+2*Z*f*f)
            if np.max(abs(b))<1.e-9:break
            assert m.min()>0
            t-=b/m
        assert np.max(abs(b))<1.e-7
        return t,m,w
    t,M,w=roots(0.,E)
    def av(a):return (w*a).sum((1,2),keepdims=True)
    def val(v):return jk(v.ravel())
    def pred(v):return val(-v/M)
    f=F-av(F);z=E+t*t*Q;Z=z-av(z)
    def contribution(P,R):
        return av(R+2*t*R*f+(P-av(P))*(2*t*Q+2*f*Z))
    def ps(v):
        a=params(n,v,t0);c=a[-1]/v
        b=.5*(a[:8]-a[8:16])*v**np.r_[3,5:12]
        return np.insert(b,1,(3*c*c*b[0]+v/3)/c**3)
    # Since the log is affine in sqrt(r) and r, use a symmetric step in sqrt(r).
    dh=.004;lo=(np.sqrt(r)-dh)**2;hi=(np.sqrt(r)+dh)**2
    a=evals(hi);b=evals(lo)
    P=((a[:,0]-b[:,0])/(hi-lo)).reshape(h)
    R=K*((a[:,6:]-b[:,6:])*g).sum(1).reshape(h)/(hi-lo)
    ps0,G=basis(pt.C,(ps(hi)-ps(lo))/(hi-lo));Rs=K*(G*g).sum(1).reshape(h)
    potential=av(f*V);spin=contribution(ps0,Rs);charge=contribution(P-ps0,R-Rs)
    slope=-(potential+spin+charge)/M
    def shift(A):return roots(A[:,0].reshape(h)-y[:,:,0],A[:,5].reshape(h))[0]
    fd=(shift(a)-shift(b))/(hi-lo)
    out=dict(t=val(t+t0),slope=val(slope),potential=pred(potential),spin=pred(spin),charge=pred(charge),fd=val(fd),difference=val(fd-slope),
        ess=1/(w[0]**2).sum()/E.size,prediction={v:val(t+t0+slope*(v-r)) for v in (20,30,34,40,50,60,90)})
    if tag=='bare26_30':
        out['sqrtPrediction']={v:val(t+t0+slope*2*np.sqrt(r)*(np.sqrt(v)-np.sqrt(r))) for v in (37,50,75,110)}
    print(tag,*(np.round(out[k],4).tolist() for k in ['t','slope','potential','spin','charge','difference']),flush=True)
    return out
if __name__=='__main__':
    data={}
    for tag in sys.argv[1:]:
        data[tag]=run(tag)
        (dest/'implicit.json').write_text(json.dumps(data,indent=1))
