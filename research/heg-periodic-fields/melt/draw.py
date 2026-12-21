import sys
sys.path.insert(0,'cycles')
from big import *
import evaluator
def pack(g,p):
    c=p["coeff"]
    if len(c)==22:
        par=packed(g,np.r_[c[:20],c[-1]],2)
        par[34]=c[-2];par[37:100]=p['angular'].ravel()
        if 'ext' in p:par[36]=1;par[100:145]=p['ext']
    else:par=packed(g,c,2)
    return par
def weights2(n,r):
    if (n,r)!=(74,30):return params_for(n,r,'all' if n<=42 else 'joint')
    from theory import reference
    z=dict(np.load('melt/pr78.npz'))
    base=np.r_[np.concatenate([z[k] for k in ('u_par','u_anti','eta_par','eta_anti','p')]),np.zeros(4),np.sqrt(n*np.pi)*r/2]
    return dict(base=base,angular=reference(SimpleNamespace(z=z,n=n,d=2)),coeff=np.r_[np.zeros(20),1.,0.])
def sample(item,repeat=False):
    n,r=map(int,item.split('_'))
    p=weights2(n,r)
    b=p['base'];c=p['coeff']
    g=SimpleNamespace(n=n,u=n//2,d=2,r=r,L=np.sqrt(n*np.pi),p=b)
    par=pack(g,p)
    seed=(7100000 if repeat else 6100000)+1000*n+r
    def draw(m,warm,steps,stride):
        y=np.empty((m,steps,7+2*n))
        targets.native.sample(2,n,n//2,r,b.ctypes.data,seed,m,warm,steps,stride,.21*(30/r)**.25*(14/n)**.15,None,y.ctypes.data,par.ctypes.data,None)
        return y
    f=evaluator.make(n,r)
    y=draw(2,100,4,3)
    err=max(abs(f(p,row[7:]*r)[1]-row[0]) for row in y.reshape(-1,7+n*2))
    print(item,err,flush=True)
    assert err<1.e-6
    y=draw(16,2000,1024,6) if repeat else draw(12,1600,768,5) if item=='74_30' else draw(16,2200,1536,6)
    np.save(cache/(("hold" if repeat else "panel")+item),y)
    print(item,y[:,-1,6].mean(),rh(y[:,:,0]),flush=True)
if __name__=='__main__':
    for i in sys.argv[1:]:sample(i)

