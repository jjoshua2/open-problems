"""Re-evaluate pinned 26-electron PR families on the same nodal target draws."""
from stable import *
from theory import features,reference
from hashlib import sha256
from urllib.request import urlopen
agp=ct.CDLL('./nodes/agp.so')
agp.nodes.argtypes=libn.nodes.argtypes;agp.nodes.restype=None
def compare(n,r,updated=False):
    info=json.load(open(dest/'refs.json'))[str(n)]
    path=Path(f'../ng{n}.npz')
    url='https://raw.githubusercontent.com/jjoshua2/open-problems/'+info['ref']+'/'+info['checkpoint']
    if not path.exists():path.write_bytes(urlopen(url,timeout=60).read())
    assert sha256(path.read_bytes()).hexdigest()==info['sha256']
    p=np.load(path)
    item=f'26_{r}'
    x=np.load(cache/f'nwalk{item}.npy')[:,::2].copy()
    h=x.shape[:2];x=x.reshape(-1,52)
    y=np.load(cache/f'stable{item}.npy').reshape(64,1536,-1)[:,::2].reshape(-1,58)
    g=Gas(26,r)
    if updated:
        x=np.load(cache/f'responseX{item}.npy')[:,::2].copy()
        h=x.shape[:2];x=x.reshape(-1,52)
        y=np.load(cache/f'responseA{item}.npy').reshape(48,2048,-1)[:,::2].reshape(-1,58)
    field=np.load(f'nodes/response-{item}.npz')['field'] if updated else getj(g)
    cur=amplitude(g,x,field)
    K=5e5/g.n/r**2
    if n==45:
        np.testing.assert_array_equal(reference(g),p['angular'])
        np.testing.assert_allclose(p['base'],np.r_[g.p,np.zeros(4),g.L*g.r/2])
        q=draw(g,p['coeff'],2,x=x)
        ell=q[:,0];e=q[:,5]
        z=det(g,x,zero)[:,0]
        delta=q[:,6:]-z[:,3:]-cur[:,6:]
    else:
        g.z=p
        g.p=np.concatenate([p[k] for k in ['u_par','u_anti','eta_par','eta_anti','p']])
        par=np.r_[g.p,np.zeros(4),g.r*g.L/2]
        c=np.r_[np.zeros(14),p['agp_bcs'],p['agp_g1']]
        assert c.shape==(21,)
        def compute(x):
            z=np.zeros((len(x),55))
            agp.nodes(26,g.r,par.ctypes.data,len(x),x.ctypes.data,1,c.ctypes.data,z.ctypes.data)
            return z
        z=compute(x)
        def div(d):return np.trace(compute(x[0]+d*np.eye(52))[:,3:])
        d=.0001
        err=abs((8*(div(d)-div(-d))-div(2*d)+div(-2*d))/(12*d)-z[0,2])
        assert err<1e-5,err
        # Use the SJB pair amplitude and the new PR determinant as reference.
        b=amplitude(g,x,field=np.zeros(41))
        u=features(g,x,True)[:,0]
        ell=b[:,0]+z[:,0]+u[:,0]
        K=5e5/g.n/r**2
        e=b[:,4]*1e6/g.n/r-K*(b[:,2]+z[:,2]+((b[:,6:]+z[:,3:])**2).sum(1)-(u[:,1:]**2).sum(1))
        delta=b[:,6:]+u[:,1:]-cur[:,6:]
    adj=cur[:,4]*1e6/g.n/r-K*(cur[:,2]+z[:,2]+((cur[:,6:]+z[:,3:])**2).sum(1)-(delta**2).sum(1))
    d=2*(ell-y[:,2]);w=np.exp(d-d.max())
    gain=pair(np.stack([w,w*e],1).reshape(*h,2),np.stack([np.ones_like(w),y[:,0]],1).reshape(*h,2))
    a=dict(pr=n,gain=gain,ess=w.mean()**2/(w*w).mean(),share=w.reshape(h).sum(1).max()/w.sum(),max_w=w.max()/w.mean())
    a['matched']=pair(np.stack([w,w*adj],1).reshape(*h,2),np.stack([np.ones_like(w),y[:,0]],1).reshape(*h,2))
    if n!=45:a['lap_err']=err
    print(item,a,flush=True)
    store(('responsePR' if updated else 'pr')+str(n),a)
if __name__=='__main__':
    for p,r in [(45,10),(42,30),(41,20)]:compare(p,r)
    compare(42,30,True)
