"""Full-exterior conditional free exchange reference on the oblique half-twisted cell."""
from translate import *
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
def batch(x,s,check=False,oriented=False):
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
    far=(r2>6.6**2)&(r2>(rad[:,:,None]+rad[:,None,:])**2)
    def dot(a,b):return (far*(a[:,:,None]*b[:,None,:].conj()).real).sum((1,2))
    ok=(p==2)|(p==4)
    if oriented:
        z=ok.astype(float)
        u=dot(z,z)
        # Marginals weighted under identical distance and spin selection.
        def mu(Q):return (far*(Q[:,:,None]*z[:,None,:])).sum((1,2))
        a=mu(A);r=mu(R)
        return np.column_stack([u,a.real,a.imag,r.real,r.imag,dot(A,A),dot(R,A)])
    g=np.column_stack([far.sum((1,2)),dot(H,H),dot(ok.astype(float),ok),dot(A,A),dot(R,A),abs(H.mean(1))**2])
    return np.column_stack([out.reshape(len(x),6),g])
def run(t):
    y=np.load(cache/(t+'.npy'),mmap_mode='r')[:,::3]
    s=System(2,30,'fluid')
    x=y[:,:,7:].reshape(-1,64,2)
    z=np.vstack([batch(x[i:i+48],s,i==0) for i in range(0,len(x),48)]).reshape(*y.shape[:2],-1)
    a,b,c,d,e,f,g,h,j,k,l,m=[leave(z[:,:,i]) for i in range(z.shape[-1])]
    ans={name:err(v) for name,v in dict(p2=a/64,p4=d/64,excess2=(b-c)/a,excess4=(e-f)/d,gap=(e-f)/d-(b-c)/a,hex=h/g,axis=k/j,adjusted=l/j,global6=m).items()}
    print(t,'gap,hex,adjusted',*[np.round(ans[q],6).tolist() for q in ('gap','hex','adjusted')],flush=True)
    (dest/('texture'+t+'.json')).write_text(json.dumps(ans,indent=1))
if __name__=='__main__':
    for t in sys.argv[1:]:run(t)
