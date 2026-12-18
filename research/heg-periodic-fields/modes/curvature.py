"""Check quadratic amplitude solvers after the joint nodal move."""
from verify import *
from relax import raw
def trial(item):
    key='all-'+item
    g,_,v=source(item)
    c=np.load(root/(key+'.npz'))['node']
    x=np.load(cache/('newmode'+key+'.npy'))
    e,_,_,l,_,_=details(g,x,v,c)
    a=json.load(open(root/'data'/(key+'.json')))
    assert abs(a['local']['energy'][0]-e.mean())<1.e-7
    np.savez(cache/('observed'+item),e=e,l=l)
    cap=6 if g.d==3 else 1.5
    K=5e5/g.n/g.r**2
    m=len(x)//2
    n=m*x.shape[1]
    mu=np.vstack([raw(g,q)[:,:,0].copy() for q in chunks(x[:m],512)]).mean(0)
    A=np.zeros((len(mu),len(mu)));B=A.copy();C=A.copy();f=np.zeros_like(mu);d=f.copy()
    E=e[:n]-e[:n].mean()
    for i,q in enumerate(chunks(x[:m],512)):
        z=raw(g,q)
        t=z.transpose(0,2,1)@v[:-1]
        a=(t[:,0]+v[-1])/cap
        p=(1+a**6)**(-7/6)
        dp=-7*p*a**5/(cap*(1+a**6))
        b=z[:,:,0]-mu
        U=z[:,:,1:]*p[:,None,None]+(dp[:,None]*b)[:,:,None]*t[:,None,1:]
        W=U.transpose(0,2,1).reshape(-1,len(mu))
        A+=K*(W.T@W)
        r=E[i*512:i*512+len(q)]
        F=b*p[:,None]
        f+=F.T@r;d+=F.sum(0)
        B+=2*(F.T*r)@F
        C+=(b.T*(r*dp))@b
    d/=n
    B-=2*(np.outer(f,d)+np.outer(d,f))
    L=np.linalg.inv(np.linalg.cholesky(A+.0001*np.diag(A.diagonal())))
    variants={}
    for label,M in [('gradient',B*0),('weight',B),('second',B+C)]:
        w,R=np.linalg.eigh(L@M@L.T)
        z=-L.T@R@((R.T@(L@f))/(1+np.maximum(w,0)))
        c2=v+np.r_[z,-mu@z]
        variants[label]=dict(v=c2.tolist(),bounds=[w.min(),w.max()],negative=int((w<0).sum()),pred=(-2*z@f-z@(A+M)@z)/n)
    tables={k:[] for k in variants}
    for q in chunks(x[m:],512):
        z=raw(g,q)
        a=contract(z,v,cap)
        for label,model in variants.items():
            b=contract(z,np.array(model['v']),cap)-a
            tables[label].append(np.stack([np.exp(2*b[:,0]),K*(b[:,1:]**2).sum(1)],1))
    h=x[m:].shape[:2]
    for k,j in tables.items():
        D=np.vstack(j).reshape(*h,2)
        w=D[:,:,0];D[:,:,1]=w*(D[:,:,1]+e[n:].reshape(h))
        tables[k]=D
        variants[k].update(gain=pair(np.stack([np.ones_like(w),e[n:].reshape(h)],2),D),ess=w.mean()**2/(w*w).mean(),extra=pair(tables['gradient'],D))
    print(item,[(k,np.round([*j['gain'],*j['extra'],j['ess']],4)) for k,j in variants.items()],flush=True)
    save('curvature'+item,variants)
if __name__=='__main__':
    for i in sys.argv[1:]:trial(i)
