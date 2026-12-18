from largecell import *
from pathlib import Path
from validate import assess, chunks, bank, test, train, source, forecast
from scipy.optimize import minimize
from train import compact
mode=ct.CDLL('./return/modes.so')
mode.batch.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_int,ct.c_void_p,ct.c_void_p,ct.c_int,ct.c_int,ct.c_void_p,ct.c_int]
mode.batch.restype=None
root=Path("return")
widths=[.48,.68,.95,1.35]
def modes(g,x,order=2,ranks=2):
    x=np.ascontiguousarray(x,dtype=float).reshape(-1,g.n*g.d)
    w=np.array(widths)
    out=np.zeros((len(x),len(w)*(2+3*ranks),1+g.n*g.d))
    assert g.n<=116 and ranks in [1,2]
    mode.batch(g.d,g.n,g.u,g.L,len(x),x.ctypes.data,out.ctypes.data,order,len(w),w.ctypes.data,ranks)
    return out

def dataset(item):
    n,r=map(int,item.split('_'))
    if (n,r) in paths:
        return Large(n,r),np.load(f'../banks/full{item}.npy')
    g=Gas(n,r)
    return g,bank(g,31000)
def data(g,y,order):
    F,Q=[],[]
    for a in chunks(y,256):
        z=modes(g,a[:,7:],order)
        F.append(z[:,:,0].copy())
        Q.append(z[:,:,1:]@z[:,:,1:].transpose(0,2,1)*(5e5/g.n/g.r**2))
    return np.vstack(F),np.vstack(Q),y[:,:,5].flatten()
def obj(x,e,Q,c,cap):
    # Sixth-power saturation preserves the perturbation through fifth order.
    f=x@c
    h=1+(f/cap)**6
    z=f*h**(-1/6)
    p=h**(-7/6)
    dp=-7*p*(f/cap)**5/(cap*h)
    t=Q@c
    v=t@c
    w=np.exp(2*z);w/=w.sum()
    E=e+v*p*p
    a=w@E
    grad=2*(x.T@(w*p*(E-a+v*dp))+t.T@(w*p*p))
    return a,grad,1/(len(w)*(w@w))
def fit(d,cap=1.5,idx=None,reg=.001,basis=None):
    f,Q,e=d
    e=e-e.mean()
    mu=f.mean(0)
    if basis is None:basis=np.eye(f.shape[1])[:,idx] if idx is not None else np.eye(f.shape[1])
    if basis.shape[1]<f.shape[1]:
        Q=(basis.T@Q)@basis
    x=(f-mu)@basis
    K=Q.mean(0)
    R=reg*np.diag(np.maximum(K.diagonal(),1.e-9))
    U=np.linalg.inv(np.linalg.cholesky(K+R).T)
    def fn(a):
        c=U@a;val,grad,ess=obj(x,e,Q,c,cap)
        return val+c@R@c,U.T@(grad+2*R@c)
    res=minimize(fn,np.zeros(len(K)),jac=True,method='BFGS',tol=1e-5,options={'maxiter':90})
    c=basis@U@res.x
    if abs(res.jac).max()>.01:print('fit warning',res.message,abs(res.jac).max(),flush=True)
    return np.r_[c,-mu@c],float(res.fun)

def arms(g,y,order,C,cap):
    ans=[]
    for a in chunks(y,256):
        z=modes(g,a[:,7:],order)
        t=(z.transpose(0,2,1)@C[:-1]).transpose(0,2,1)
        arg=t[:,:,0]+C[-1];h=1+(arg/cap)**6
        ans.append(np.stack([arg*h**(-1/6),np.sum(t[:,:,1:]**2,2)*h**(-7/3)*5e5/g.n/g.r**2],2))
    return np.concatenate(ans).reshape(*y.shape[:2],-1,2)
def compare(g,y,d,ref=None):
    if ref is None:ref=np.zeros_like(d[:,:,:1])
    a,_=assess(g,y,np.concatenate([np.zeros_like(ref),ref,d],2))
    return a
def indices(g,A):
    return [i for i in range(32) if i%8 in A and (g.u<g.n or i%8 in (0,2,5))]
def screen(item):
    g,y=dataset(item)
    small=isinstance(g,Gas)
    y1,y2=(y[:,:512],bank(g,41000)[:,:256]) if small else (y[:12],y[12:])
    if small:
        dd=np.load(f'../banks/{item}_delta.npy')[32:,:256]
    out={}
    for order in [2,6]:
        d=data(g,y1,order)
        models={}
        for name,A in [('pair',[0,1]),('vec',[0,1,2,3,4]),('all',list(range(8)))]:
            c,v=fit(d,idx=indices(g,A))
            models[name]=c.tolist()
        x=arms(g,y2,order,np.array(list(models.values())).T,1.5)
        a=compare(g,y2,x)
        out[order]=dict(models=models,stats=a)
        print(item,order,'gains',np.round(np.subtract(a['energy'][0],a['all_energy'][2:]),2),'ess',np.round(a['weights_ess'][2:],2),'old' if small else '',np.round(np.subtract(a['energy'][0],assess(g,y2,dd)[0]['energy'][1:]),2) if small else '',flush=True)
    json.dump(out,open(root/f'screen/{item}.json','w'),indent=1)
if __name__=='__main__':
 for item in sys.argv[1:]:screen(item)
