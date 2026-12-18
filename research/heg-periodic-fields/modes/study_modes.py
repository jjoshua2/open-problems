from walk import *
def library(name):
    lib=ct.CDLL('./modes/'+name+'.so')
    for k in ['nodes','simulate']:
        f=getattr(lib,k);f.argtypes=getattr(libn,k).argtypes;f.restype=None
    return lib
fund=library('fund')
def dets(g,x,c,lib=fund):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    c=np.ascontiguousarray(c,dtype=float).reshape(-1,23)
    a=np.empty((len(x),len(c),3+x.shape[1]))
    par=g.p if len(g.p)==41 else np.r_[g.p,np.zeros(4),g.r*g.L/2]
    lib.nodes(g.n,g.r,par.ctypes.data,len(x),x.ctypes.data,len(c),c.ctypes.data,a.ctypes.data)
    return a
def old(item,stride=1):
    if item.startswith('74'):
        g,c,o,s=init(item)
        x=np.load(cache/f'wave{item}.npy')[:,::stride,7:]
        z=np.load(cache/f'truth{item}.npz')
        return g,np.zeros(23),x,z['local'][:,::stride].flatten(),z['grad'][:,::stride].reshape(-1,g.n*g.d),library('big')
    g,v,c=source(item)
    resp=item in ('14_90','26_30')
    x=np.load(cache/f"{'responseX' if resp else 'nwalk'}{item}.npy",mmap_mode='r')
    z=np.load(cache/f"{'responseA' if resp else 'stable'}{item}.npy",mmap_mode='r').reshape(*x.shape[:2],-1)[:,::stride].reshape(-1,6+g.n*g.d)
    return g,np.r_[v,np.zeros(6)],x[:,::stride],z[:,0],z[:,6:],fund
def evals(g,x,e,G,v,cs,lib):
    d=dets(g,x,np.vstack([v,cs]),lib)
    A=d[:,1:,3:]-d[:,:1,3:]
    K=5e5/g.n/g.r**2
    r=d[:,1:,1]*d[:,:1,1]*np.exp(d[:,1:,0]-d[:,:1,0])
    t=e[:,None]-K*(d[:,1:,2]-d[:,:1,2]+((2*G[:,None,:]+A)*A).sum(2))
    return r,t
def report(x,e,r,t,labels):
    h=x.shape[:2]
    d=vals(r,t,h)
    b=np.stack([np.ones_like(e),e],1).reshape(*h,2)
    ans={}
    for i,k in enumerate(labels):
        w=r[:,i]**2
        ans[k]=dict(gain=pair(b,d[:,:,i]),ess=w.mean()**2/(w*w).mean(),maxw=w.max(),flip=int((r[:,i]<0).sum()))
    return ans
def screen(item):
    g,v,x,e,G,lib=old(item,2 if item.startswith('74') else 6)
    m={}
    for j,k in [(17,'spin'),(18,'charge')]:
        for a in ([-.002,-.0005,.0005,.002,.014] if j==17 else [-.0005,.0005]):
            m[k+str(a)]=v+np.eye(23)[j]*a
    if g.n!=74:
        m['literal']=v.copy();m['literal'][8:10]=[.08,-.04]
    r,t=evals(g,x,e,G,v,list(m.values()),lib)
    ans=report(x,e,r,t,m)
    print(item,[(k,np.round([*u['gain'],u['ess']],4).tolist()) for k,u in ans.items()],flush=True)
    save('spin'+item,dict(v=v.tolist(),shape=x.shape,result=ans))
if __name__=='__main__':
    for i in sys.argv[1:]:screen(i)
