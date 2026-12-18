"""Primary direct estimator. Never divide the new wavefunction by an old determinant."""
from checknode import *
amplib=ct.CDLL('./nodes/amp.so')
amplib.sample.argtypes=[I,I,I,R,P,I,I,I,I,I,R,P,P,P,P];amplib.sample.restype=None
def amplitude(g,x,field=None):
    x=np.ascontiguousarray(x).reshape(-1,g.n*g.d)
    p=np.r_[g.p,np.zeros(4),g.r*g.L/2]
    b=np.zeros((len(x),6+g.n*g.d))
    amplib.sample(g.d,g.n,g.u,g.r,p.ctypes.data,0,len(x),0,0,0,0.,x.ctypes.data,b.ctypes.data,None,None)
    v=getj(g) if field is None else field
    q=calc(g,x,v) if g.d==3 else layer(g,v,6,x)
    b[:,0]+=q[:,0];b[:,2]+=q[:,1];b[:,6:]+=q[:,2:]
    return b
def direct(g,x,v,field=None):
    a=amplitude(g,x,field)
    z=det(g,x,[zero,v])
    K=5e5/g.n/g.r**2
    G=a[:,None,6:]+z[:,:,3:]
    V=a[:,4]*1e6/g.n/g.r
    e=V[:,None]-K*(a[:,2,None]+z[:,:,2]+(G*G).sum(2))
    kin=V+K*(G[:,1]**2).sum(1)
    return np.column_stack([e[:,1],e[:,0],a[:,0]+z[:,1,0],z[:,1,0]-z[:,0,0],kin,z[:,1,1]*z[:,0,1],G[:,1]])
def run(item,second=False):
    g=Gas(*map(int,item.split('_')))
    v=weights(item);f=Model(g,v)
    key=('extra' if second else 'stable')+item
    if second:
        seed=991000+g.r*10
        x,t=f.sample(seed,chains=48,count=3072)
    else:
        seed=json.load(open(dest/f'check{item}.json'))['seed']
        x=np.load(cache/f'nwalk{item}.npy')
    H=x.shape[:2]
    a=direct(g,x,v)
    np.save(cache/f'{key}',a)
    e,b,l,d,kin,sgn=a[:,:6].T
    w=np.exp(-2*d)
    err=max(abs(f(x[:,:4])-l.reshape(H)[:,:4].flatten()))
    assert err<1e-7
    gain=pair(np.stack([w,w*b],1).reshape(*H,2),np.stack([np.ones_like(e),e],1).reshape(*H,2))
    ans=dict(seed=seed,shape=H,err=err,local=descr(e.reshape(H)),kinetic_gap=se((e-kin).reshape(H)),log_rhat=rh(l.reshape(H)),gain=gain,ess=w.mean()**2/(w*w).mean(),max_weight=w.max(),share=w.reshape(H).sum(1).max()/w.sum(),flips=int((sgn<0).sum()))
    if not second:
        old=np.load(cache/f'nenergy{item}.npy')[:,0]
        i=np.argmax(abs(old-e))
        ans.update(max_diff=abs(old[i]-e[i]),row=int(i),old=old[i],correct=e[i],median_diff=np.median(abs(old-e)))
    else:ans['accept']=t[1]
    print(item,ans,flush=True)
    store(key,ans)
if __name__=='__main__':
    for q in sys.argv[1:]:run(q.strip('+'),q.endswith('+'))
