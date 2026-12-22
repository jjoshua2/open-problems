"""Parity-adapted two-determinant trial families. Optimize only on a subset of the 32 bank."""
from start import *
libm=ct.CDLL('./joint/modes.so')
libm.modes64.argtypes=[I,V,V];libm.modes64.restype=None
def waves(x):
    x=np.ascontiguousarray(x.reshape(-1,128));a=np.empty((len(x),15,130))
    libm.modes64(len(x),x.ctypes.data,a.ctypes.data);return a
# Reflection about -pi/6 leaves the half twist invariant modulo a reciprocal lattice vector.
axis=np.array([np.sqrt(.75),-.5]);reflect=2*np.outer(axis,axis)-np.eye(2)
flip=np.array([1.,-1,1,-1,1,-1]+[1]*9)
perm=np.r_[:10,11,10,12,14,13]
def components(m,y):
    x=y[:,:,7:].reshape(-1,64,2);u=m.ev(m.alt,x)
    assert np.max(abs(y[:,:,0].ravel()-u[:,0]))<1.e-7
    m.s.site[30:32]=np.array([3.5,2])@m.s.recip
    v=m.ev(m.alt,x);m.s.site[30:32]=np.array([1.5,-2])@m.s.recip
    return x,u,v
def tests(m,y):
    x,u,v=components(m,y[:1,:9]);a=waves(x);b=waves(x@reflect)
    w=m.ev(m.alt,x@reflect)
    assert np.all(w[:,2]==v[:,2]);assert np.max(abs(w[:,0]-v[:,0]))<1.e-7
    np.testing.assert_allclose(w[:,3:].reshape(-1,2)@reflect,v[:,3:].reshape(-1,2),atol=1e-8)
    np.testing.assert_allclose(a[:,perm,:2]*flip[:,None],b[:,:,:2],atol=1e-8)
    def fd(h):
        d=np.eye(128)*h;z=x[0].ravel();s,t=np.split(waves(np.r_[z+d,z-d]),2)
        g=(s[:,:,0]-t[:,:,0]).T/(2*h)
        lap=np.trace((s[:,:,2:]-t[:,:,2:])/(2*h),axis1=0,axis2=2)
        return np.c_[lap,g]
    E=(4*fd(1.e-4)-fd(2.e-4))/3-a[0,:,1:]
    assert abs(E).max()<1.e-6
    return dict(reflectLog=float(max(abs(w[:,0]-v[:,0]))),derivatives=abs(E).max())
families=dict(plain=[],spin=[3,4,8],hex=[5,6,9],charge=[1,2,7],stripe=[13,14,15],bragg=[10,11,12],orient=list(range(1,10)),all=list(range(1,16)))
def prepare(id,step=1):
    m=Parent(id);y=bank('f'+id)[:,::step];checks=tests(m,y)
    x,u,v=components(m,y);V=y[:,:,4].ravel()
    E=lambda a:V-m.K*(a[:,1]+(a[:,3:]**2).sum(1))
    np.testing.assert_allclose(E(u),y[:,:,5].ravel(),atol=2.e-6,rtol=0)
    l=.5*np.logaddexp(2*u[:,0],2*v[:,0])
    A=u[:,2]*np.exp(u[:,0]-l);B=v[:,2]*np.exp(v[:,0]-l)
    Ea,Eb=E(u),E(v);K=m.K;ref=A*A*Ea+B*B*Eb
    rows={pm:[] for pm in (-1,1)};W=[];obs=[]
    for i in range(0,len(x),128):
        ix=slice(i,i+128);a,b=A[ix,None],B[ix,None]
        z=waves(x[ix]);z=np.concatenate([np.zeros((len(z),1,130)),z],1);z[:,0,0]=1
        w=z[:,np.r_[0,1+perm]]*np.r_[1,flip][None,:,None]
        f,g=z[:,:,0],w[:,:,0];df,dg=z[:,:,2:],w[:,:,2:]
        ga,gb=u[ix,3:],v[ix,3:]
        dot=lambda q,d:np.einsum('ij,ikj->ik',q,d)
        L=a*Ea[ix,None]*f;R=b*Eb[ix,None]*g
        dl=-K*a*(z[:,:,1]+2*dot(ga,df));dr=-K*b*(w[:,:,1]+2*dot(gb,dg))
        cur=K*a[:,:,None]*b[:,:,None]*(f[:,:,None]*dot(ga-gb,dg)[:,None,:]-g[:,:,None]*dot(ga-gb,df)[:,None,:])
        for pm in (-1,1):
            t=a*f+pm*b*g
            dt=a[:,:,None]*df+pm*b[:,:,None]*dg
            P=t[:,:,None]*(L+pm*R)[:,None,:]
            direct=P+t[:,:,None]*(dl+pm*dr)[:,None,:]
            H=P+K*(dt@dt.transpose(0,2,1))+pm*cur
            rows[pm].append((t,H,direct))
        ss=f[:,10:13].mean(1);ds=f[:,13:16].mean(1)
        obs.append(np.c_[ss,ds,f[:,7:10],np.sum((f[:,10:13]-ss[:,None])**2,1)])
    shape=y.shape[:2]
    arr=dict(ref=ref.reshape(shape),obs=np.concatenate(obs).reshape(*shape,6))
    for pm,pref in [(-1,'odd'),(1,'even')]:
        t,H,D=[np.concatenate(v) for v in zip(*rows[pm])]
        arr[pref]=t.reshape(*shape,16)
        for k,q in [('H',H),('D',D)]:arr[pref+k]=q.reshape(*shape,16,16).mean(1)
    np.savez(cache/('form'+id),**arr)
    store('check'+id,checks)
def fit_models(data):
    co={};idx=slice(None,len(data['ref'])//2);ref=data['ref'][idx].mean()
    for k in ('odd','even'):
        x=data[k][idx].reshape(-1,16);H0=data[k+'H'][idx].mean(0)
        for key,cols in families.items():
            Q=np.eye(16)[:,[0]+cols]
            Q[0,1:]=-x[:,0]@x[:,cols]/(x[:,0]@x[:,0])
            U=x@Q;S=U.T@U/len(x);H=Q.T@H0@Q-ref*S;H=(H+H.T)/2
            H[1:,1:]+=np.diag(4*np.diag(S)[1:])
            val,r=eigh(H,S);g=r[:,0]/r[0,0]
            hnorm=np.sqrt(max(0,g[1:]@S[1:,1:]@g[1:]/S[0,0]))
            g[1:]*=min(1.,.4/max(.001,hnorm))
            co[k+key]=(Q@g).tolist()
    return co
def evaluate(data,co,cut):
    obs=data['obs'][cut:];ref=leave(data['ref'][cut:])
    result={'base':dict(energy=err(ref),obs=[err(leave(a)) for a in obs.transpose(2,0,1)])}
    for name,c in co.items():
        k='odd' if name.startswith('odd') else 'even'
        a=data[k][cut:]@c;w=a*a;d=leave(w)
        en=leave(data[k+'H'][cut:]@c@np.array(c))/d
        direct=leave(data[k+'D'][cut:]@c@np.array(c))/d
        if name.endswith('plain'):base=en
        result[name]=dict(energy=err(en),vsAA=err(ref-en),vsParity=err(base-en),directMinusIBP=err(direct-en),
          ess=w.mean()**2/(w*w).mean(),peak=w.max()/w.mean(),obs=[err(leave(w*o)/d) for o in obs.transpose(2,0,1)],shift=[err(leave(w*o)/d-leave(o)) for o in obs.transpose(2,0,1)])
    return result
if __name__=='__main__':
    for id in ['F32','F31','F33','F30']:
        prepare(id)
        with np.load(cache/('form'+id+'.npz')) as z:data=dict(z)
        if id=='F32':co=fit_models(data);store('coeff32',co)
        ans=evaluate(data,co,len(data['ref'])//2 if id=='F32' else 0)
        store('modes'+id,ans);print(id,[(k,np.round(ans[k]['vsAA'],3),np.round(ans[k]['directMinusIBP'],3)) for k in ['oddplain','oddall','evenall']],flush=True)
