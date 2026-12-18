"""One Dirichlet projection and independent paired ratio tests."""
from direct import *
powers=ct.CDLL('./unified/power.so').powers
powers.argtypes=[I,R,P,P];powers.restype=None
def limit(t,cap):
    h=1+(t/cap)**6
    return t*h**(-1/6),h**(-7/6)
def contract(z,c,cap):
    q=z.transpose(0,2,1)@c[:-1]
    q[:,0],p=limit(q[:,0]+c[-1],cap)
    q[:,1:]*=p[:,None]
    return q
def fields(g,c,s,v,x):
    x=np.ascontiguousarray(x).reshape(-1,42)
    f=modes(g,x,6)
    p=np.zeros((len(x),24,43))
    powers(len(x),2*np.pi/g.L,x.ctypes.data,p.ctypes.data)
    h=contract(f,c,1.5)
    u=p[:,:12].transpose(0,2,1)@s[np.array(norms)+1]
    u[:,0]=np.tanh((u[:,0]-s[1])*s[0]);u[:,1:]*=(1-u[:,0,None]**2)*s[0]
    z=np.concatenate([f,p[:,:12],h[:,None],u[:,None],p[:,12:]],1)
    a=contract(z[:,:46],v,1.5)
    return z,h+u+a
def data(r):
    return np.load(cache/f'ux{r}.npy',mmap_mode='r'),np.load(cache/f'ue{r}.npy')
def project(r,x,e):
    g,c,s,v,p,fn=setup(r)
    K=5e5/g.n/g.r**2
    A=np.zeros((58,58));m=np.zeros(58);l=np.zeros(58);d=np.zeros(58)
    e=e.ravel()-e.mean()
    for i,t in enumerate(chunks(x,1024)):
        z,y=fields(g,c,s,v,t)
        if i==0:
            np.testing.assert_allclose(terms(g,t[:4]),z[:4,:46],atol=1e-9)
            np.testing.assert_allclose(fn(t[:8])-g.draw(x=t[:8])[:,0],y[:8,0],atol=1e-8)
        U=z[:,:,1:].transpose(0,2,1).reshape(-1,58)
        A+=U.T@U
        d+=U.T@y[:,1:].ravel()
        m+=z[:,:,0].sum(0)
        l+=z[:,:,0].T@e[i*1024:i*1024+len(t)]
    m/=len(e)
    raw=list(range(44));spin=raw+list(range(46,58))
    vec=[j for j in raw if j>=32 or j%8<5]
    estimates={}
    for label,idx,reg in [('raw',raw,1e-5),('spin',spin,1e-5),('vec',vec,1e-5),
                         ('ridge',raw,.001),('charge',list(range(32,44)),1e-5),
                         ('short',vec[:-8],1e-5),('all',list(range(58)),1e-5)]:
        R=A+reg*np.diag(A.diagonal())
        q=np.zeros(58)
        q[idx]=np.linalg.solve(R[np.ix_(idx,idx)],(d-l/K)[idx])
        estimates[label]=np.r_[q,-m@q].tolist()
    return estimates
def transfers(r):
    def w(r):return np.asarray(models(r)['tie']['v'])[:44]
    m=load(r)[0].mean(0)
    def center(q):
        z=np.r_[q,-1.,-1.]
        return np.r_[z,-m@z]
    result={}
    a,d=(30,60) if r<60 else (60,90)
    for t in [.5,1,4/3]:
        result[f'inter{t:g}']=center(w(a)+(w(d)-w(a))*((r**t-a**t)/(d**t-a**t)))
    for t in [0,.5,1,4/3,2]:result[f'scale{t:g}']=center(w(60)*(r/60)**t)
    return result
def evaluate(r,x,e,est):
    g,c,s,v,p,fn=setup(r)
    K=5e5/g.n/g.r**2
    trials={'free':(v,1.5,1),'tie':(models(r)['tie']['v'],1.5,1),'tight':(models(r)['tight']['v'],1.5,1)}
    if r in [40,70,80]:trials.update({k:(u,1.5,1) for k,u in transfers(r).items()})
    for k,u in est.items():
        for cap in ([2.5,3,4,6,10] if k in ['raw','spin'] else [6]):
            trials[f'{k}{cap:g}']=(u,cap,0)
    C=np.column_stack([np.pad(u,(0,59-len(u)),constant_values=0) if len(u)==59 else np.r_[u[:-1],np.zeros(12),u[-1]] for u,_,_ in trials.values()])
    caps=np.array([t[1] for t in trials.values()])
    old=np.array([t[2] for t in trials.values()])
    part=[]
    for t in chunks(x,512):
        z,y=fields(g,c,s,v,t)
        q=z.transpose(0,2,1)@C[:-1]
        q[:,0],p=limit(q[:,0]+C[-1],caps)
        q[:,1:]*=p[:,None]
        q+=(z[:,44]+z[:,45])[:,:,None]*old-y[:,:,None]
        assert np.max(abs(q[:,:,0]))<1e-8
        w=np.exp(2*q[:,0])
        part.append(np.stack([w,K*(q[:,1:]**2).sum(1)],2))
    z=np.vstack(part).reshape(*e.shape,-1,2)
    z[:,:,:,1]=z[:,:,:,0]*(e[:,:,None]+z[:,:,:,1])
    ans={}
    for j,key in enumerate(trials):
        t=z[:,:,j];w=t[:,:,0]
        ans[key]=dict(gain=pair(z[:,:,0],t),vs_tie=pair(z[:,:,1],t),ess=w.mean()**2/(w*w).mean(),share=w.sum(1).max()/w.sum())
    return ans
def study(r):
    x,e=data(r)
    est=project(r,x[:32],e[:32])
    record(f'project{r}',est)
    a=evaluate(r,x[32:],e[32:],est)
    record(f'test{r}',a)
    print(r,[(k,tuple(np.round([*u['gain'],u['ess']],3).tolist())) for k,u in a.items()],flush=True)
if __name__=='__main__':
    for r in sys.argv[1:]:study(int(r))
