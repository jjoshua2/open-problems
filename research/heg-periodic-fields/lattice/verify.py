"""Independent NumPy log, parity and analytic kinetic checks including nonorthogonal images."""
from solve import *
def psi(s,p,X):
    x=X.reshape(s.n,s.d);L=s.L;P=np.linalg.inv(L)
    def shift(v):
        return v-np.rint(v@P)@L
    z=0.;sign=1
    for pos,site in zip(np.split(x,2),np.split(s.x,2)):
        if s.kind=='fluid':
            w=pos@s.site.T;A=np.stack([np.cos(w),np.sin(w)],2).reshape(len(pos),-1)
        else:
            v=pos[:,None]-site;A=0
            for t in product(range(-1,2),repeat=s.d):
                a=np.rint(v@P)+t
                u=v-a@L;q=(u*u).sum(-1);y=np.clip((1-4*q/L[0,0]**2)/.36,0.,1.)
                A+=np.exp(-.5*p[0]*q)*y**3*(10-15*y+6*y*y)*(1-2*(a[:,:,0]%2) if s.d==2 else 1)
        a,b=np.linalg.slogdet(A);z+=b;sign*=a
    i,j=np.triu_indices(s.n,1)
    v=shift(x[i]-x[j])
    r=np.sqrt(np.minimum.reduce([np.sum((v-np.array(t)@L)**2,1) for t in product(range(-1,2),repeat=s.d)]))
    spin=np.where((i<s.n//2)==(j<s.n//2),1.,-1.)
    z-=np.sum(s.r/(s.d+spin)*1.3/6*np.maximum(1-r/1.3,0)**6)
    for k,c in enumerate([.85,1.20,1.60,2.15,2.65,3.04,4.1,5.5,7.58][:(s.size-1)//2]):
        b=r/c;z+=np.sum((p[1+k]+spin*p[1+k+(s.size-1)//2])*np.maximum(1-b,0)**4*(1+4*b))
    return sign,z
def run(d,r,kind):
    s=System(d,r,kind);p=np.array(s.projection(96)['cubic']['params'])
    if kind=='fluid':p[0]=0
    rng=np.random.default_rng(7709)
    x=s.x+.27*rng.normal(size=s.x.shape)
    if kind=='fluid':x=rng.random(s.x.shape)@s.L
    z=[x.copy() for _ in range(d+2)];z[1][[2,8]]=z[1][[8,2]]
    for i in range(d):z[i+2][0]+=s.L[i]
    Y,F=s.evaluate(p,np.stack(z),True)
    check=np.array([psi(s,p,t) for t in z])
    assert np.array_equal(Y[:,2],check[:,0])
    assert (Y[:,2]/Y[0,2]).tolist()==([1,-1,-1,1] if d==2 else [1,-1,1,1,1])
    err=max(np.max(abs(Y[:,0]-check[:,1])),np.ptp(Y[:,0]))
    def fd(h):
        dz=h*np.eye(s.h)
        a=s.evaluate(p,x.ravel()+dz)[0][:,0];b=s.evaluate(p,x.ravel()-dz)[0][:,0]
        return np.r_[(a-b)/(2*h)-Y[0,3:],(a+b-2*Y[0,0]).sum()/h**2-Y[0,1]]
    v=(4*fd(.0006)-fd(.0012))/3
    direction=rng.normal(size=p.shape);direction[0]*=p[0]>0
    dp=1e-5*direction
    dv=(s.evaluate(p+dp,x)[0]-s.evaluate(p-dp,x)[0])[0]/2e-5
    error=np.max(abs(np.r_[dv[0],dv[3:]]-direction@F[0]))
    out=dict(log=err,grad=max(abs(v[:-1])),lap=v[-1],energy=abs(v[-1])*5e5/(s.n*r*r),params=error)
    print(d,kind,out,flush=True)
    return out
if __name__=='__main__':
    res={str(d)+k:run(d,r,k) for d,r,k in [(3,90,'crystal'),(2,30,'crystal'),(2,30,'fluid')]}
    (dest/'verify.json').write_text(json.dumps(res,indent=1))
