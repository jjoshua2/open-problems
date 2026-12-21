"""Spin relabeling with full exterior conditioning. Square, unpolarized, closed shell."""
from features import *
from itertools import combinations
pair=np.array(list(combinations(range(6),2)))
def waves(x):
    n=x.shape[1];u=n//2;L=np.sqrt(n*np.pi)
    g=np.mgrid[-7:8,-7:8].reshape(2,-1).T
    m=(g*g).sum(1);idx=m.argsort()
    assert m[idx[u-1]]<m[idx[u]]
    return np.exp(1j*(x@(g[idx[:u]]*2*np.pi/L).T))
def probabilities(x,verify=False,axes=False):
    n=x.shape[1];u=n//2;L=np.sqrt(n*np.pi);U=waves(x)
    # Solve only two systems for each many-body configuration.
    B=np.stack([U@np.linalg.inv(U[:,s*u:(s+1)*u]) for s in range(2)],1)
    dx=x[:,:,None]-x[:,None]
    dx-=L*np.rint(dx/L)
    ids=np.argpartition((dx*dx).sum(-1),6,axis=2)[:,:,:7]
    r,j=np.indices(ids.shape[:2])
    ids=ids[ids!=j[:,:,None]].reshape(*r.shape,6)
    d=dx[r[:,:,None],j[:,:,None],ids]
    order=np.argsort(np.arctan2(d[:,:,:,1],d[:,:,:,0]),axis=2)
    q=np.take_along_axis(ids,order,axis=2)
    same=(q<u)==(j[:,:,None]<u)
    p=same.sum(2)
    out=np.zeros((len(x),2,9))
    if axes:
        r2=(dx*dx).sum(-1)
        rad=np.sqrt(np.take_along_axis(r2,q,axis=2).max(2))
        dirs=(d[:,:,:,0]+1j*d[:,:,:,1])**2/(d*d).sum(-1)
        H=(dirs**3).mean(2)
        A=np.zeros(H.shape,complex);res=A.copy()
    err=0.
    for sec,k in enumerate([2,4]):
        t,i=np.where(p==k)
        # Sort the minority to the first two rows but retain their slot indices.
        a=np.argsort(same[t,i] if k==4 else ~same[t,i],axis=1)
        h=np.take_along_axis(q[t,i],a,axis=1)
        s=h[:,0]//u
        M=B[t[:,None,None],s[:,None,None],h[:,2:,None],h[:,None,:2]%u]
        J=B[t[:,None,None],1-s[:,None,None],h[:,:2,None],h[:,None,2:]%u]
        def minors(V):
            m=np.concatenate([np.broadcast_to(np.eye(2),(len(V),2,2)),V],axis=1)
            b,c=m[:,pair[:,0]],m[:,pair[:,1]]
            return b[:,:,0]*c[:,:,1]-c[:,:,0]*b[:,:,1]
        w=abs(minors(M)*minors(-J.transpose(0,2,1)))**2
        w/=w.sum(1,keepdims=True)
        if verify:
            for l in range(min(len(t),5)):
                P=[]
                for ij in pair:
                    h0=h[l];y=np.arange(n)
                    y[h0[:2]]=h0[ij]
                    y[h0[2:]]=np.delete(h0,ij)
                    A=U[t[l],y]
                    P.append(abs(np.linalg.det(A[:u])*np.linalg.det(A[u:]))**2)
                err=max(err,np.max(abs(P/np.sum(P)-w[l])))
        sep=abs(a[:,pair[:,0]]-a[:,pair[:,1]])
        obs=(sep[:,0]==3).astype(float);prob=(w*(sep==3)).sum(1)
        if axes:
            units=np.take_along_axis(dirs[t,i],a,axis=1)
            orient=(1 if k==2 else -1)*.5*(units[:,pair[:,0]]+units[:,pair[:,1]])
            A[t,i]=orient[:,0]
            res[t,i]=orient[:,0]-(w*orient).sum(1)
            continue
        hex2=abs(np.exp(6j*np.arctan2(d[t,i,:,1],d[t,i,:,0])).mean(1))**2
        good=hex2>.25
        # p is invariant under all proposed swaps, as is the geometry.
        vals=np.stack([np.ones(len(t)),obs,prob,good,obs*good,prob*good,1-(w*w).sum(1),
                   prob*(1-prob),(obs-prob)**2],1)
        np.add.at(out[:,sec],t,vals)
    if axes:return r2,rad,H,A,res,(p==2)|(p==4)
    return out,err
def jk(z):
    return [z[0],z[1:].std()*np.sqrt(len(z)-2)]
def run(tag):
    if tag=='star74':
        y=np.load(cache/'star74.npy');h=y.shape[:2];x=y[:,:,7:].reshape(-1,148)
    else:
        x,e,*_=coords(tag);h=e.shape
    n=x.shape[1]//2
    z=[];err=0.
    for start in range(0,len(x),80):
        a,b=probabilities(x[start:start+80].reshape(-1,n,2),start==0)
        z.append(a);err=max(err,b)
    assert err<1.e-8
    raw=np.vstack(z).reshape(*h,2,9)
    def analyze(v):
        c=v.sum(1);a=np.concatenate([c.sum(0)[None],c.sum(0)[None]-c])
        ans={}
        for key,b in [('all',a[:,:,:3]),('regular',a[:,:,3:6]),('other',a[:,:,:3]-a[:,:,3:6])]:
            f=b[:,:,1:3]/b[:,:,:1];r=f[:,:,0]-f[:,:,1]
            ans[key]=dict(obs=[jk(q) for q in f[:,:,0].T],free=[jk(q) for q in f[:,:,1].T],
                 residual=[jk(q) for q in r.T],gap=jk(r[:,1]-r[:,0]),share=(b[0,:,0]/a[0,:,0]).tolist())
        ans['regular_minus_other']=jk(((a[:,:,4]-a[:,:,5])/a[:,:,3]-(a[:,:,1]-a[:,:,2]-a[:,:,4]+a[:,:,5])/(a[:,:,0]-a[:,:,3]))@[-1,1])
        ans['move']=(a[0,:,6]/a[0,:,0]).tolist()
        return ans
    ans=analyze(raw)
    ans['time']=[analyze(z)['all']['gap'] for z in np.split(raw,2,axis=1)]
    ans['err']=float(err);ans['counts']=raw[:,:, :,0].sum((0,1)).tolist()
    print(tag,np.round(ans['all']['residual'],5),np.round(ans['all']['gap'],5),flush=True)
    (dest/('exterior'+tag+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
