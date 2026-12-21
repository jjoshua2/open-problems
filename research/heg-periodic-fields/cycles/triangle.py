from iterate import *
import grok
def features(g,x):
    q=np.array([a for a in grok.product(range(-2,3),repeat=3) if a>(0,)*3 and (g.d==3 or not a[2]) and np.dot(a,a)<=4])
    vals=[];names=[]
    S=np.ones((g.n,1));S[g.u:]=-1
    for css in [False,True]:
        A,keys,I,J,L,o,c=(grok._css6_geometry if css else grok._bisp8_geometry)(q,(q*q).sum(1))
        A=A[:,:g.d]*(2*np.pi/g.L)
        z=np.exp(1j*(x.reshape(-1,g.n,g.d)@A.T))
        r=z.sum(1);s=(z*S).sum(1) if css else r
        for b,key in enumerate(keys):
            i,j,l=[q[o==b] for q in (I,J,L)]
            u,v,w=r[:,i],s[:,j],s[:,l]
            val=(u*v*w).real.mean(1)
            def df(i,a):return -(z[:,:,i]*a[:,None,:]).imag@A[i]
            d=(df(i,v*w)+(S if css else 1)*(df(j,u*w)+df(l,u*v)))/len(i)
            vals.append(np.column_stack([val,d.reshape(len(x),-1)]))
            names.append(('css' if css else 'ccc')+str(key))
    return np.stack(vals,1),names
def run(item):
    g,v,c=start(item.split('-')[0])
    if '-' in item:
        z=np.load(cache/('walk'+item+'.npz'))
        x=z['x'][::1,::2];e=z['e'].reshape(32,1280)[:,::2]
        q=dict(np.load(out/(item+'.npz')))
        c=q['field']
    else:
        z=np.load(cache/('init'+item+'.npz'));x=z['x'];e=z['e'].reshape(x.shape[:2])
    half=len(x)//2
    k=5e5/g.n/g.r**2;cap=6 if g.d==3 else 1.5
    X=x.reshape(-1,g.n*g.d)
    tests=features(g,X[:2])[0];eps=.00001
    d=np.eye(X.shape[1])*eps
    fd=(features(g,X[0]+d)[0][:,:,0]-features(g,X[0]-d)[0][:,:,0])/(2*eps)
    err=np.max(abs(fd.T-tests[0,:,1:]));assert err<1e-5
    a=[];b=[];q=[]
    for t in chunks(X,128):
        f,names=features(g,t)
        base=raw(g,t).transpose(0,2,1)@c[:-1]
        base[:,0]+=c[-1]
        a.append(f[:,:,0].copy());b.append(base[:,0].copy())
        G=np.concatenate([f[:,:,1:],base[:,None,1:]],1)
        q.append(k*(G@G.transpose(0,2,1)))
    A=np.vstack(a);B=np.concatenate(b);Q=np.vstack(q)
    m=len(A)//2;mu=A[:m].mean(0);A-=mu
    y,p=limit(B,cap)
    dp=-7*p*(B/cap)**5/(cap*(1+(B/cap)**6))
    F=A*p[:,None];E=e.ravel()[:m]-e[:half].mean()
    l=F[:m].T@E
    U=np.concatenate([p[:m,None,None]*np.eye(len(names)),(A[:m]*dp[:m,None])[:,:,None]],2)
    H=(U@Q[:m]@U.transpose(0,2,1)).sum(0)
    res={}
    for name in ['ccc','css','both']:
        ids=np.array([name=='both' or a.startswith(name) for a in names])
        u=np.zeros(len(names))
        u[ids]=-np.linalg.solve((H+.01*np.diag(H.diagonal()))[ids][:,ids],l[ids])
        Y,P=limit(B+A@u,cap)
        grad=np.column_stack([P[:,None]*u,P-p])
        cost=np.einsum('ni,nij,nj->n',grad,Q,grad)
        w=np.exp(2*(Y-y))[m:].reshape(half,-1)
        t=np.stack([w,w*(e[half:]+cost[m:].reshape(half,-1))],2)
        gain=pair(np.stack([np.ones_like(w),e[half:]],2),t)
        res[name]=dict(gain=gain,ess=w.mean()**2/(w*w).mean(),w=u.tolist(),offset=-mu@u)
    if '-' in item:
        q=dict(np.load(out/(item+'.npz')))
        q['field'][-1]-=mu@u
        q['node_ext']=np.zeros(6)
        for css,key in [(False,'bisp'),(True,'bisp_css')]:
            Q=np.array([a for a in grok.product(range(-3,4),repeat=3) if a>(0,)*3])
            keys=(grok._css6_geometry if css else grok._bisp8_geometry)(Q,(Q*Q).sum(1))[1]
            q[key]=np.array([dict(zip(names,u)).get(('css' if css else 'ccc')+str(b),0.) for b in keys])
        fn=grok.make(instance(g));fp=tested.make(instance(g))
        original=dict(np.load(out/(item+'.npz')))
        check=np.array([fn(q,g.r*t)[1]-fp(original,g.r*t)[1] for t in X[:10]])
        assert abs(check-(Y-y)[:10]).max()<1.e-6
        np.savez(out/('tri-'+item+'.npz'),**q)
    print(item,[(a,b['gain']) for a,b in res.items()],flush=True)
    (out/'data'/('triangle'+item+'.json')).write_text(json.dumps(dict(names=names,err=err,fits=res),indent=1))
if __name__=='__main__':
    for i in sys.argv[1:]:run(i)
