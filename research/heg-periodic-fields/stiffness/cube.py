"""3D size controls with common short-range polynomials in rs coordinates."""
from sweep import targets,rh,descr,cache,ct,np,out,sys,json
from pathlib import Path
sys.path.insert(0,'shells')
from features import feat,old,narrow,a3

def base(n,r):
    b=np.load('unified/params-rs%d.npz'%r)['base']
    L=(14*4*np.pi/3)**(1/3);q0=(2*np.pi/L)**2
    q=q0*(14/n)**(2/3)*np.arange(1,5)
    raw=14*q0*np.arange(1,5)*b[32:]
    f=np.interp(q,q0*np.arange(5),np.r_[-np.sqrt(3*r),raw])
    return np.r_[b[:32],f/(n*q),np.zeros(4),L*r/2]
def sample(n,r):
    b=base(n,r)
    seed=13000000+n*100+r
    h=(16,640)
    y=np.empty((*h,7+n*3));step=.17*(30/r)**.25*(14/n)**.15
    targets.native.sample(3,n,n//2,r,b.ctypes.data,seed,h[0],1800,h[1],5,step,None,y.ctypes.data,None,None)
    np.save(cache/('cube%d_%d'%(n,r)),y)
    return y
def jack(a):
    return [a[0],a[1:].std()*np.sqrt(len(a)-2)]
def analyze(item):
    n,r=map(int,item.split('_'));path=cache/('cube'+item+'.npy')
    y=np.load(path) if path.exists() else sample(n,r)
    L=(n*4*np.pi/3)**(1/3)
    x=y[:,:,7:].reshape(-1,n*3)
    v=dict(params=base(n,r).tolist(),accept=y[:,-1,6].mean(),logrh=rh(y[:,:,0]),energy=descr(y[:,:,5]),half=L/2)
    print(item,'drawn',v['logrh'],v['energy'],flush=True)
    for key,win in [('wide',old),('tight',narrow(3)),('isolated',(a3,1.93,1.93-a3))]:
        q=[]
        for i in range(0,len(x),96):
            g=feat(x[i:i+96],3,win)[:,[0,1,9,12],1:]
            q.append(g@g.transpose(0,2,1))
        c=np.vstack(q).reshape(len(y),-1,4,4).mean(1)
        a=np.concatenate([c.sum(0)[None],c.sum(0)[None]-c])
        z=a[:,0,:]/a[:,0,:1]
        v[key]=dict(beta=jack(-z[:,1]),R2=jack(a[:,0,1]**2/a[:,0,0]/a[:,1,1]),image=jack(z[:,2]-z[:,3]),scalar=jack(z[:,3]),imbalance=jack(-z[:,1]-z[:,2]))
    print(item,[(k,round(v[k]['beta'][0],6),round(v[k]['image'][0],6)) for k in ['wide','tight','isolated']],flush=True)
    (out/('cube'+item+'.json')).write_text(json.dumps(v,indent=1))
if __name__=='__main__':
    for item in sys.argv[1:]:analyze(item)
