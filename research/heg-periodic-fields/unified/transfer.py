"""Amplitude co-interpolation at fixed target backflow, using spacing units."""
from spin import *
def paircoef(r):
    g=Gas(14,r)
    p=g.p[:16].reshape(2,8)*float(r)**np.r_[3,5:12]
    return np.insert(p,1,(3*(g.L/2)**2*p[:,0]-r*np.array([.25,.5]))/(g.L/2)**3,axis=1)
def pairdelta(g,x,p):
    i,j=np.triu_indices(14,1)
    t=((i<7)!=(j<7)).astype(int)
    h=x.reshape(-1,14,3)
    d=h[:,i]-h[:,j];d-=g.L*np.round(d/g.L)
    r=np.linalg.norm(d,axis=2);a=np.minimum(0.,r-g.L/2)
    u=v=0.
    for coef in p[t].T[::-1]:
        v=v*r+u
        u=u*r+coef
    q=d*((a*a*(a*v+3*u))/r)[:,:,None]
    z=np.zeros_like(h)
    for l in range(14):
        z[:,l]=q[:,i==l].sum(1)-q[:,j==l].sum(1)
    return np.column_stack([(u*a**3).sum(1),z.reshape(len(x),-1)])
def run(r):
    x,e=data(r);x=x[32:];e=e[32:]
    g,c,s,v,p,fn=setup(r)
    a,b=(30,60) if r<60 else (60,90)
    t=(r-a)/(b-a)
    u=spinvec(a)*(1-t)+spinvec(b)*t
    dq=Gas(14,a).p[32:36]*(1-t)+Gas(14,b).p[32:36]*t-g.p[32:36]
    dp=paircoef(a)*(1-t)+paircoef(b)*t-paircoef(r)
    assert np.max(abs(3*(g.L/2)**2*dp[:,0]-(g.L/2)**3*dp[:,1]))<1e-8
    # One unlabelled target centering pass. No adjustment of target nodes.
    t0=np.vstack([fields(g,c,s,v,q)[0][:,np.r_[0:44,46:58],0] for q in chunks(data(r)[0][:2],512)]).mean(0)
    u[-1]=-t0@u[:-1]
    w=spinvec(r)
    y=[]
    for q in chunks(x,512):
        z,old=fields(g,c,s,v,q)
        h=z[:,np.r_[0:44,46:58]]
        target=contract(h,w,6)
        trial=contract(h,u,6)
        shell=z[:,32:36].transpose(0,2,1)@dq
        delta=pairdelta(g,q,dp)
        d=np.stack([target,trial,trial+shell,trial+delta,trial+shell+delta],1)-old[:,None]
        y.append(np.stack([d[:,:,0],5e5/14/r**2*(d[:,:,1:]**2).sum(2)],2))
    y=np.vstack(y).reshape(*e.shape,-1,2)
    y[:,:,:,0]=np.exp(2*(y[:,:,:,0]-y[:,:,:,0].max((0,1))))
    y[:,:,:,1]=y[:,:,:,0]*(e[:,:,None]+y[:,:,:,1])
    a={}
    for j,k in enumerate(['target','field','plus_shell','plus_pair','both']):
        d=y[:,:,j];w=d[:,:,0]
        a[k]=dict(cost=pair(d,y[:,:,0]),ess=w.mean()**2/(w*w).mean(),share=w.sum(1).max()/w.sum())
    print(r,a,flush=True)
    record(f'transfer{r}',a)
if __name__=='__main__':
    for r in sys.argv[1:]:run(int(r))
