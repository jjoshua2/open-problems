from projection import *
band=ct.CDLL('./unified/libbands.so').bands
band.argtypes=[I,R,I,P,P];band.restype=None
def fields2(g,x):
    assert g.n%2==0 and g.n<=116 and g.L*6/(2*np.pi)<20
    x=np.ascontiguousarray(x).reshape(-1,2*g.n)
    z=np.zeros((len(x),16,1+g.n*2))
    band(g.n,2*np.pi/g.L,len(x),x.ctypes.data,z.ctypes.data)
    return z
def measure(item):
    g=init(item)[0]
    y=np.load(cache/f'wave{item}.npy')
    e=np.load(cache/f'truth{item}.npz')['local']
    u=np.random.default_rng(109).normal(size=g.n*2);u/=np.linalg.norm(u)
    x=y[0,0,7:]
    a,b,c=fields2(g,np.stack([x,x+1e-5*u,x-1e-5*u]))
    err=max(abs((b[:,0]-c[:,0])/2e-5-a[:,1:]@u))
    assert err<1e-6
    m=len(y)//2
    F=[];Q=[]
    for h in chunks(y[:,:,7:],256):
        z=fields2(g,h)
        F.append(z[:,:,0].copy())
        Q.append((z[:,:,1:]@z[:,:,1:].transpose(0,2,1))*(5e5/g.n/g.r**2))
    f=np.vstack(F);q=np.vstack(Q)
    L=m*y.shape[1]
    A=q[:L].mean(0);mu=f[:L].mean(0)
    grad=(f[:L]-mu).T@(e[:m].ravel()-e[:m].mean())/L
    names=['current','charge','spin','both','high','highspin']
    models={};arms=[]
    for k,ix in zip(names[1:],[range(8),range(8,16),range(16),[3,4,5,6,7,11,12,13,14,15],range(11,16)]):
        v=np.zeros(16)
        v[ix]=np.linalg.solve((A+.01*np.diag(A.diagonal()))[np.ix_(ix,ix)],-grad[ix])
        models[k]=np.r_[v,-mu@v].tolist()
        w,p=limit((f[L:]-mu)@v,1.5)
        cost=((q[L:]@v)@v)*p*p
        arms.append(np.stack([w,cost],1).reshape(m,-1,2))
    z=y[m:].copy();z[:,:,5]=e[m:]
    a=stats(g,z,np.stack([np.zeros_like(arms[0])]+arms,2),names)
    a['models']=models;a['error']=err
    print(item,[(k,h['current']['gain'],h['current']['se']) for k,h in a['by_trial'].items()],a['weights_ess'],flush=True)
    record('bands'+item,a)
if __name__=='__main__':
    for item in sys.argv[1:]:measure(item)
