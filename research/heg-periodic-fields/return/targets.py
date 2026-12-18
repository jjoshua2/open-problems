"""Draw the actual corrected density independently of the reweighting calculation."""
from confirm import *
from theory import reference
native=ct.CDLL('./return/native.so')
native.sample.argtypes=lib.sample.argtypes
native.sample.restype=None

def packed(g,c,order):
    p=np.zeros(154)
    if len(c)==41:
        p[145]=1.
        p[146:154]=c[32:40]
        c=np.r_[c[:32],c[-1]]
    p[0]=order;p[1]=2 if len(c)==33 else 1
    if len(c)==22:
        p[34]=c[-2]
        p[37:100]=reference(g).ravel()
        if 'cext' in g.z:
            p[36]=1
            p[100:145]=g.z['cext']
        c=np.r_[c[:-2],c[-1]]
    assert len(c) in (21,33) and order in (2,6)
    p[2:len(c)+1]=c[:-1];p[35]=c[-1]
    return p

def draw(g,c,order,x=None,seed=171000,count=512,thin=3,burn=800,chains=24,spec=None):
    p=packed(g,c,order)
    base=g.p if len(g.p)==41 else np.r_[g.p,np.zeros(4),g.L*g.r/2]
    if x is not None:
        x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
        chains=len(x)
    out=np.empty((chains,count,7+g.n*g.d) if x is None else (chains,6+g.n*g.d))
    step=.21*(30/g.r)**.25*(14/g.n)**.15
    native.sample(g.d,g.n,g.u,g.r,base.ctypes.data,seed,chains,burn,count,thin,step,None if x is None else x.ctypes.data,out.ctypes.data,p.ctypes.data,None if spec is None else spec.ctypes.data)
    return out

def audit(g,y,c,order):
    x=y[:6,0,7:]
    a=g.draw(x=x)
    b=draw(g,c,order,x=x)
    z=arrays(g,x) if len(c)==22 else modes(g,x,order,2 if len(c)==33 else 1)
    if len(c)==41:
        from shells import features2
        z=features2(g,x)
    t=z.transpose(0,2,1)@c[:-1];v=t[:,0]+c[-1]
    h=1+(v/1.5)**6;u=v*h**(-1/6);gg=t[:,1:]*h[:,None]**(-7/6)
    err=[abs(a[:,0]+u-b[:,0]).max(),abs(a[:,6:]+gg-b[:,6:]).max(),abs(a[:,5]+(gg*gg).sum(1)*5e5/g.n/g.r**2-b[:,5]).max()]
    assert max(err)<1.e-5,err
    return err
def report(g,c,order,y,seed=171000,count=512):
    err=audit(g,y,c,order)
    a=draw(g,c,order,seed=seed,count=count)
    def z(v):
        q=v.mean(1)
        return (q[::2].mean()-q[1::2].mean())/np.sqrt((q[::2].var(ddof=1)+q[1::2].var(ddof=1))/(len(q)/2))
    e=a[:,:,5].mean(1)
    m=np.abs(np.exp((2j*np.pi/g.L)*a[:,:,7:].reshape(*a.shape[:2],g.n,g.d)).mean(2))**2
    m=m.mean(2)
    ans=dict(err=err,energy=[e.mean(),e.std(ddof=1)/np.sqrt(len(e))],rhat=[rhat(a[:,:,j]) for j in [0,5]]+[rhat(m)],start=[z(a[:,:,j]) for j in [0,5]]+[z(m)],accept=a[:,-1,6].min(),max_density=m.max(),mean_density=m.mean(),chains=len(e),count=count)
    for name,x in [('random',np.random.default_rng(8713).uniform(-g.L/2,g.L/2,(64,g.n*g.d))),('equilibrium',a[:,::max(count//16,1),7:].reshape(-1,g.n*g.d))]:
        v=draw(g,c,order,x=x)[:,0]
        ans[name]={t:float((2*(draw(g,c,order,x=x*t)[:,0]-v)+g.n*g.d*np.log(t)).max()) for t in [.08,.14,.3,.5,.7,.85]}
    return ans

if __name__=='__main__':
 for item in sys.argv[1:]:
    g,y=dataset(item);t=time.time()
    if isinstance(g,Large):
        c=np.array(json.load(open(root/f'screen/{item}.json'))['2']['models']['all'])
    else:
        c=np.array(frozen[item]['pairs3d'])
    a=report(g,c,2,y,count=384 if g.n>=57 else 512)
    json.dump(a,open(root/f'checks/direct_{item}.json','w'),indent=1)
    print(item,round(time.time()-t,1),np.round(a['energy'],3),np.round(a['rhat'],3),np.round(a['start'],3),a['accept'],flush=True)
