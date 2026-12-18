"""Score pinned PRs with the same determinant and positive-factor separation as nodes."""
from verify import *
from compare import agp,reference,features,sha256
def check(item,first=False):
    pr={'14_30':52,'14_60':50,'14_90':65,'26_10':45,'26_20':41,'26_30':42}[item]
    key=('law-' if pr==45 else 'all-')+item
    g,v,c=source(item)
    x=np.load(cache/('newmode'+key+'.npy'))
    if pr in (41,42) and not first:x=np.load(cache/('fresh'+item+'.npy'))[:,::4].copy()
    if first:x=x[:,::2].copy()
    H=x.shape[:2]
    x=x.reshape(-1,x.shape[2])
    if pr in (41,42) and not first:
        t=np.load(cache/('freshobs'+item+'.npz'))
        e,l=[t[k].reshape(40,-1)[:,::4].flatten() for k in ('e','l')]
    elif pr==45 or first:
        node=np.array(json.load(open(root/'data'/(key+'.json')))['v'])
        e,_,_,l,_,_=details(g,x,c,node)
    else:
        a=np.load(cache/('observed'+item+'.npz'))
        e,l=a['e'],a['l']
    cur=amplitude(g,x,c)
    K=5e5/g.n/g.r**2
    if g.n==14:
        z=det(g,x,zero)[:,0]
        diff=calc(g,x,getj(g))-calc(g,x,c)
        ell=cur[:,0]+z[:,0]+diff[:,0]
        delta=diff[:,2:]
    else:
        info=json.load(open(dest/'refs.json'))[str(pr)]
        path=Path('../ng%d.npz'%pr)
        assert sha256(path.read_bytes()).hexdigest()==info['sha256']
        p=np.load(path)
        if pr==45:
            np.testing.assert_array_equal(reference(g),p['angular'])
            np.testing.assert_allclose(p['base'],np.r_[g.p,np.zeros(4),g.L*g.r/2])
            q=draw(g,p['coeff'],2,x=x)
            ell=q[:,0]
            z=det(g,x,zero)[:,0]
            delta=q[:,6:]-z[:,3:]-cur[:,6:]
        else:
            g.z=p
            g.p=np.concatenate([p[k] for k in ['u_par','u_anti','eta_par','eta_anti','p']])
            par=np.r_[g.p,np.zeros(4),g.r*g.L/2]
            w=np.r_[np.zeros(14),p['agp_bcs'],p['agp_g1']]
            assert w.shape==(21,)
            z=np.zeros((len(x),55))
            agp.nodes(26,g.r,par.ctypes.data,len(x),x.ctypes.data,1,w.ctypes.data,z.ctypes.data)
            b=amplitude(g,x,field=np.zeros(41))
            u=features(g,x,True)[:,0]
            ell=b[:,0]+z[:,0]+u[:,0]
            delta=b[:,6:]+u[:,1:]-cur[:,6:]
    adj=cur[:,4]*1e6/g.n/g.r-K*(cur[:,2]+z[:,2]+((cur[:,6:]+z[:,3:])**2).sum(1)-(delta**2).sum(1))
    w=np.exp(2*(ell-l)-np.max(2*(ell-l)))
    a=dict(pr=pr,ess=w.mean()**2/(w*w).mean(),max_w=w.max()/w.mean(),max_share=w.reshape(H).sum(1).max()/w.sum())
    a['gain']=pair(np.stack([w,w*adj],1).reshape(*H,2),np.stack([np.ones_like(w),e],1).reshape(*H,2))
    print(item,a,flush=True);save(('first' if first else 'vs')+str(pr),a)
if __name__=='__main__':
    for i in sys.argv[1:]:check(i.strip('+'),i.endswith('+'))
