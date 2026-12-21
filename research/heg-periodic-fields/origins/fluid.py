"""Cubic spin-balanced SJB. Natural-gradient updates, energies in microHa/e."""
from factorial import *
from analyze import leave,jk
import cube
lib=ct.CDLL('./origins/gas3.so')
lib.sample.argtypes=targets.native.sample.argtypes;lib.sample.restype=None
lib.features.argtypes=[ct.c_int,ct.c_double,ct.c_int,ct.c_void_p,ct.c_void_p];lib.features.restype=None
def start(n,r):
    p=cube.base(n,r);return np.r_[p,p[32:36],np.zeros(24)]
def adjust(p,r,t):
    q=p.copy();q[41:67]+=t[:26]
    for off,s in [(0,1),(8,-1)]:
        q[off:off+4]+=(t[26:30]+s*t[30:34])/q[40]**np.r_[3,5,6,7]
    q[32:36]=q[41:45]
    return q
def call(p,n,r,x):
    x=np.ascontiguousarray(x);y=np.empty((len(x),6+3*n))
    lib.sample(3,n,n//2,r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,y.ctypes.data,None,None)
    return y
def draw(p,n,r,seed,h=(12,320),burn=1200):
    y=np.empty((*h,7+3*n))
    step=.18*(30/r)**.24*(14/n)**.10
    lib.sample(3,n,n//2,r,p.ctypes.data,seed,h[0],burn,h[1],5,step,None,y.ctypes.data,None,None)
    return y
def fields(x,n,c):
    x=np.ascontiguousarray(x);Y=np.empty((len(x),34,1+3*n))
    lib.features(n,c,len(x),x.ctypes.data,Y.ctypes.data);return Y
def check(n,r):
    p=start(n,r);x=np.ascontiguousarray(np.load(cache/('cube%d_%d.npy'%(n,r)))[0,:12,7:])
    ref=np.empty((len(x),6+3*n));targets.native.sample(3,n,n//2,r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,ref.ctypes.data,None,None)
    A=call(p,n,r,x)
    err=np.max(abs(A-ref));assert err<1e-6,err
    F=fields(x,n,p[40]/r)
    t=np.random.default_rng(654).normal(size=34)*.0003
    p=adjust(p,r,t);B=call(p,n,r,x)
    err2=np.max(abs((B-A)[:,np.r_[0,6:6+n*3]]-np.einsum('j,ijk->ik',t,F)))
    assert err2<1e-7,err2
    p[67:]=[.002,-.003];x=x[:1]
    def fd(h):
        z=h*np.eye(n*3)
        plus=call(p,n,r,x+z);minus=call(p,n,r,x-z);a=call(p,n,r,x)[0]
        return np.r_[(plus[:,0]-minus[:,0])/(2*h)-a[6:],(plus[:,0]+minus[:,0]-2*a[0]).sum()/h**2-a[2]]
    diff=(4*fd(.0004)-fd(.0008))/3
    assert np.max(abs(diff))<2e-3,diff[-1]
    return dict(agreement=err,amplitude=err2,grad=np.max(abs(diff[:-1])),lap=abs(diff[-1]))
def stats(y):
    return dict(energy=descr(y[:,:,5]),logrh=rh(y[:,:,0]),accept=y[:,-1,6].mean())
def prep(y,n,r,p):
    x=y[:,:,7:].reshape(-1,n*3);E=y[:,:,5].ravel();K=5e5/n/r**2
    q=[];f=[]
    for i in range(0,len(x),96):
        z=fields(x[i:i+96],n,p[40]/r);f.append(z[:,:,0].copy())
        g=z[:,:,1:];q.append(g@g.transpose(0,2,1))
    f=np.vstack(f);q=K*np.vstack(q)
    return E,f-f.mean(0),q
def update(y,n,r,p):
    E,f,q=prep(y,n,r,p)
    c=f.T@(E-E.mean())/len(E);G=q.mean(0)
    s=np.sqrt(np.diag(G));A=G/np.outer(s,s)
    t=-np.linalg.solve(A+.003*np.eye(34),c/s)/s
    # Compare fixed fractions by a one-dimensional line search. Low-overlap cases take a damped step.
    a=f@t;u=(q@t)@t
    def gain(v):
        w=2*v*a;w=np.exp(w-w.max())
        return [v,E.mean()-w@(E+u*v*v)/w.sum(),w.mean()**2/np.mean(w*w)]
    steps=[gain(v) for v in [.25,.45,.65,.85,1.05,1.25]]
    use=max([row for row in steps if row[-1]>.24] or [[.65,0,0]],key=lambda x:x[1])[0]
    if np.std(a)>.8:use=.65
    d=adjust(p,r,t*use)
    return d,dict(gain=-t@c,sigma=np.std(a),steps=steps,use=use,step=t.tolist())
def run(n,r,loops=6):
    p=start(n,r);info=dict(check=check(n,r),traj=[])
    seed=19900000+100*n+r
    for i in range(loops+1):
        if i==0:y=np.load(cache/('cube%d_%d.npy'%(n,r)))
        elif i<loops:y=draw(p,n,r,seed+100000*i)
        else:y=draw(p,n,r,seed+100000*i,(16,800),2200)
        a=stats(y);a['params']=p.tolist()
        print(n,r,i,np.round(a['energy']['energy'],3),round(a['energy']['std'],2),round(a['logrh'],4),flush=True)
        if i<loops:
            p,a['proposal']=update(y,n,r,p)
            u=a['proposal'];print('forecast',np.round([u['gain'],u['sigma'],u['use']],4),flush=True)
        else:np.save(cache/('fluid%d_%d'%(n,r)),y)
        info['traj'].append(a)
        (dest/('fluid%d_%d.json'%(n,r))).write_text(json.dumps(info,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:run(*map(int,item.split('_')))
