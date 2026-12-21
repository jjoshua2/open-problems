"""Resolve the far signal by disjoint separation and adjust either or both axes."""
from features import *
from itertools import combinations
pair=np.array(list(combinations(range(6),2)))
def relative(x,L):
    v=x[:,:,None]-x[:,None,:]
    t=v@np.linalg.inv(L);t-=np.rint(t)
    a,b=t[...,0],t[...,1]
    w=(np.abs(2*a+b)>1)&(np.abs(a)>=np.abs(b))
    q=(np.abs(2*b+a)>1)&(~w)
    a[w]-=np.sign(a[w]);b[q]-=np.sign(b[q])
    return t@L
def batch(x,s,check=False):
    n=x.shape[1];u=n//2
    z=np.exp(1j*(x@s.site.T))
    U=np.concatenate([z.real,z.imag],2)
    B=np.stack([U@np.linalg.inv(U[:,i*u:(i+1)*u]) for i in range(2)],1)
    dx=relative(x,s.L)
    r2=(dx*dx).sum(-1)
    ids=np.argpartition(r2,6,axis=2)[:,:,:7]
    r,j=np.indices(ids.shape[:2])
    ids=ids[ids!=j[:,:,None]].reshape(*r.shape,6)
    d=dx[r[:,:,None],j[:,:,None],ids]
    order=np.argsort(np.arctan2(d[:,:,:,1],d[:,:,:,0]),axis=2)
    q=np.take_along_axis(ids,order,axis=2)
    same=(q<u)==(j[:,:,None]<u)
    p=same.sum(2)
    rad=np.sqrt(np.take_along_axis(r2,q,axis=2).max(2))
    unit=(d[:,:,:,0]+1j*d[:,:,:,1])**2/(d*d).sum(-1)
    dirs=np.take_along_axis(unit,order,axis=2);H=(dirs**3).mean(2)
    A=np.zeros_like(H);R=A.copy()
    out=np.zeros((len(x),2,3))
    for index,k in enumerate([2,4]):
        t,i=np.where(p==k)
        a=np.argsort(same[t,i] if k==4 else ~same[t,i],axis=1)
        h=np.take_along_axis(q[t,i],a,axis=1);sig=h[:,0]//u
        M=B[t[:,None,None],sig[:,None,None],h[:,2:,None],h[:,None,:2]%u]
        J=B[t[:,None,None],1-sig[:,None,None],h[:,:2,None],h[:,None,2:]%u]
        def minors(V):
            m=np.concatenate([np.broadcast_to(np.eye(2),(len(V),2,2)),V],axis=1)
            b,c=m[:,pair[:,0]],m[:,pair[:,1]]
            return b[:,:,0]*c[:,:,1]-c[:,:,0]*b[:,:,1]
        w=(minors(M)*minors(-J.transpose(0,2,1)))**2
        w/=w.sum(1,keepdims=True)
        if check:
            for l in range(min(len(t),4)):
                P=[]
                for ij in pair:
                    h0=h[l];y=np.arange(n);y[h0[:2]]=h0[ij];y[h0[2:]]=np.delete(h0,ij)
                    V=U[t[l],y]
                    P.append(abs(np.linalg.det(V[:u])*np.linalg.det(V[u:]))**2)
                assert np.max(abs(P/np.sum(P)-w[l]))<1e-7
        units=np.take_along_axis(dirs[t,i],a,axis=1)
        orient=(1 if k==2 else -1)*.5*(units[:,pair[:,0]]+units[:,pair[:,1]])
        A[t,i]=orient[:,0];R[t,i]=orient[:,0]-(w*orient).sum(1)
        sameaxis=abs(a[:,pair[:,0]]-a[:,pair[:,1]])==3
        np.add.at(out[:,index],t,np.column_stack([np.ones(len(t)),sameaxis[:,0],(w*sameaxis).sum(1)]))
    ok=(p==2)|(p==4);disjoint=r2>(rad[:,:,None]+rad[:,None,:])**2
    ans=[]
    for lo,hi in [(4,5.2),(5.2,6.6),(6.6,7.6),(7.6,10.),(6.6,10.)]:
        far=disjoint&(r2>lo**2)&(r2<=hi**2)
        def prod(a,b):return (far*(a[:,:,None]*b[:,None,:].conj()).real).sum((1,2))
        h=(H*far.sum(2)).sum(1)
        row=[far.sum((1,2)),h.real,h.imag,prod(H,H)]
        far=far&ok[:,:,None]&ok[:,None,:]
        a=(A*far.sum(2)).sum(1);q=(R*far.sum(2)).sum(1)
        ans.append(np.column_stack(row+[far.sum((1,2)),a.real,a.imag,q.real,q.imag,prod(A,A),prod(R,A),prod(R,R)]))
    return np.stack(ans,1)
def scan(key):
    y=bank(key)[:,::3];x=y[:,:,7:].reshape(-1,64,2);s=System(2,30,'fluid')
    Z=np.vstack([batch(x[i:i+48],s,i==0) for i in range(0,len(x),48)]).reshape(*y.shape[:2],5,12)
    ans=[]
    for v in Z.transpose(2,0,1,3):
        n,u,w,t,m,a,b,c,d,e,f,g=[leave(v[:,:,i]) for i in range(12)]
        ans.append({k:err(q) for k,q in dict(hex=t/n-(u*u+w*w)/n**2,axis=e/m-(a*a+b*b)/m**2,one=f/m-(a*c+b*d)/m**2,both=g/m-(c*c+d*d)/m**2).items()})
    np.testing.assert_allclose(ans[-1]['one'],result('order'+key)['exchangeConnected'],atol=1e-11)
    print(key,np.round(np.array([list(x.values()) for x in ans])*1000,4).tolist(),flush=True)
    dump('bins'+key,ans)
if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor
    with ProcessPoolExecutor(5) as pool:list(pool.map(scan,sys.argv[1:]))
