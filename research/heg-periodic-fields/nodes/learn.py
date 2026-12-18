from base import *
import os
libn=ct.CDLL('./nodes/cascade.so' if os.getenv('CASCADE') else './nodes/node.so')
libn.nodes.argtypes=[I,R,P,I,P,I,P,P];libn.nodes.restype=None
zero=np.zeros(17)
def samples(g):
    return np.load(cache/(f'sx{g.r}.npy' if g.n==14 else f'nx{g.n}_{g.r}.npy'),mmap_mode='r')
def det(g,x,c):
    assert g.n in [14,26]
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    c=np.ascontiguousarray(c,dtype=float).reshape(-1,17)
    a=np.empty((len(x),len(c),3+x.shape[1]))
    par=np.r_[g.p,np.zeros(4),g.r*g.L/2]
    libn.nodes(g.n,g.r,par.ctypes.data,len(x),x.ctypes.data,len(c),c.ctypes.data,a.ctypes.data)
    return a
def ref(g,x):
    v=getj(g);b=g.draw(x=x)
    q=calc(g,x,v) if g.d==3 else layer(g,v,6,x)
    K=5e5/g.n/g.r**2
    G=b[:,6:]+q[:,2:]
    E=b[:,5]-K*(q[:,1]+((G+b[:,6:])*q[:,2:]).sum(1))
    return np.column_stack([E,b[:,0]+q[:,0],b[:,1],b[:,4],G])
def evaluate(g,x,t,c):
    a=det(g,x,np.vstack([zero,c]))
    v=a[:,1:,3:]-a[:,:1,3:]
    d=a[:,1:,2]-a[:,:1,2]+((2*t[:,None,4:]+v)*v).sum(2)
    rat=np.exp(a[:,1:,0]-a[:,:1,0])*a[:,1:,1]*a[:,:1,1]
    return rat,t[:,:1]-5e5/g.n/g.r**2*d
def audit(g):
    x=samples(g)[:6,0].copy()
    b=g.draw(x=x);z=det(g,x,zero)[:,0]
    # Switch off Jastrow except the fixed cusp, and instead use the ratio
    # to the original determinant as the finite-difference observable.
    np.testing.assert_array_equal(z[:,1],b[:,1])
    v=np.random.default_rng(12).normal(size=17)*.003
    v[14:]*=.2
    v[:2]*=25
    h=.00015
    def fd(t):
        a=det(g,x[0]+t*np.eye(g.d*g.n),[zero,v])
        return a[:,:,0],np.array([np.trace(a[:,i,3:]) for i in (0,1)])
    u,w=fd(h),fd(-h);p,q=fd(2*h),fd(-2*h)
    a=det(g,x[:1],[zero,v])[0]
    errors=[]
    for j in range(2):
        d=(8*(u[j]-w[j])-p[j]+q[j])/(12*h)
        errors.append(float(abs(d-(a[:,3:].T if not j else a[:,2])).max()))
    print('derivatives',errors,flush=True)
    assert max(errors)<1e-5
    return errors
def train(g,x,t):
    step=1e-5
    y=[];z=[]
    for a in range(0,len(x),512):
        r,e=evaluate(g,x[a:a+512],t[a:a+512],np.eye(17)*step)
        y.append((r-1)/step)
        z.append((r*(e-t[a:a+512,:1]))/step)
    O=np.vstack(y);T=np.vstack(z)
    e=t[:,0]-t[:,0].mean()
    O-=O.mean(0)
    f=O.T@e/len(e)
    A=(O.T@(T+O*e[:,None]))/len(e)
    A=(A+A.T)/2
    models={}
    for key,ids in [('scale',range(2)),('smooth',range(2,10)),('pair',range(10)),('iter',range(14)),('agp',range(14,17)),('joint',range(17))]:
        a=A[np.ix_(ids,ids)];D=np.maximum(np.diag(a),1e-5)**.5
        a=a/D/D[:,None]
        reg=max(.002,.002-np.linalg.eigvalsh(a).min())
        v=zero.copy()
        v[ids]=-np.linalg.solve(a+reg*np.eye(len(a)),f[list(ids)]/D)/D
        models[key]=dict(c=v.tolist(),reg=reg,pred=-2*v@f-v@A@v,sd=(O@v).std())
    return models
def vals(r,e,shape):
    return np.stack([r*r,r*r*e],2).reshape(*shape,-1,2)
def score(g,x,t,models):
    c=np.vstack([v['c'] for v in models.values()])
    h=x.shape[:2]
    r,e=evaluate(g,x,t,c)
    d=vals(r,e,h)
    base=np.stack([np.ones(len(t)),t[:,0]],1).reshape(*h,2)
    result={}
    for i,k in enumerate(models):
        w=r[:,i]**2
        result[k]=dict(gain=pair(base,d[:,:,i]),ess=w.mean()**2/(w*w).mean(),flip=int((r[:,i]<0).sum()),maxw=w.max(),std=e[:,i].std())
    return result
def learn(item):
    g=Gas(*map(int,item.split('_')))
    err=audit(g)
    n=24 if g.d==3 else 16
    x=samples(g)[:2*n,::2 if g.d==3 else 1].copy()
    t=ref(g,x)
    if g.d==3:np.testing.assert_allclose(t[:,0],np.load(cache/f'se{g.r}.npy')[:2*n,::2].flatten(),atol=1e-6,rtol=0)
    np.save(cache/f'nref{item}',t)
    print(item,'base',se(t[:,0].reshape(x.shape[:2])),flush=True)
    a=n*x.shape[1]
    m=train(g,x[:n].reshape(a,-1),t[:a])
    for k,v in m.items():print(k,np.round([v['reg'],v['pred'],v['sd'],*v['c']],4),flush=True)
    s=score(g,x[n:],t[a:],m)
    print(item,[(k,np.round([*v['gain'],v['ess'],v['flip'],v['maxw']],3).tolist()) for k,v in s.items()],flush=True)
    store('fit'+item,dict(err=err,models=m,screen=s))
if __name__=='__main__':
    for item in sys.argv[1:]:learn(item)
