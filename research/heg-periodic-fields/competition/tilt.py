"""Interpolate the log density in sqrt(rs), separating ensemble nonlinearities from path curvature."""
from compete import save,bank,cache
from window import est
import numpy as np
def response(j,swap):
    if swap:
        L=np.load(cache/('logswap'+str(j)+'.npy'))[None]
        tags=['sw128_'+str(j)]
    else:
        L=np.load(cache/('cross'+str(j)+'.npz'))['log']
        tags=['dens128_'+str(r)+'_'+str(j) for r in range(30,34)]
    Y=[]
    for t in tags:
        d=np.load(cache/('omega'+t+'.npz'));v=d['sb'][:,:,1:4]
        Y.append(np.concatenate([v,v@np.array([[17.],[47.],[82.]])/146,d['cb'][:,:,1:2]],2))
    Y=np.stack(Y)
    x=np.sqrt(np.arange(30,34));u=(x-x[0])/(x[-1]-x[0])
    def estimate(i):
        l=L[:,i].reshape(-1,4);y=Y[:,i].reshape(-1,5)
        z=l-l[:,:1];v=np.exp(z);f=np.ones(4)
        if swap:den=v[:,2]
        else:
            for _ in range(100):
                den=(v/f).sum(1);a=(v/den[:,None]).mean(0);a/=a[0]
                if max(abs(a-f))<1.e-12:break
                f=a
            else:raise ArithmeticError
        # Synthetic interior is an exponential interpolation of the two endpoints only.
        def avg(v):
            w=v/den[:,None];return (w/w.sum(0)).T@y
        actual=avg(v);inter=avg(np.exp(z[:,3:]*u));line=actual[0]+u[:,None]*(actual[3]-actual[0])
        def mid(a):return (a[1]+a[2]-a[0]-a[3])*.5
        w=np.exp(z[:,3]/2)/den;w/=w.sum()
        # A midpoint quadrature of the exact curvature via the third cumulant.
        d=z[:,3];r=((d-w@d)**2*w)@(y-w@y)
        return np.stack([actual[-1]-actual[0],mid(actual),mid(line),mid(inter-line),mid(actual-inter),mid(actual-line),mid(.5*(u-.5)**2)*r])
    return np.array([estimate(slice(None))]+[estimate(np.arange(16)!=i) for i in range(16)])
def swaps(j):
    import confirm,inspect
    code=inspect.getsource(confirm.confirm).replace('vals=[];ess=[]','vals=[];ess=[];logs=[]').replace('        w=np.exp','        logs.append(2*d)\n        w=np.exp').replace('    return np.stack(vals,1),ess,check(S)','    return np.stack(logs,-1)')
    env=vars(confirm).copy();exec(code,env);np.save(cache/('logswap'+str(j)),env['confirm'](j))
if __name__=='__main__':
    import sys
    for key in sys.argv[1:]:
        if key=='swap':
            for j in range(2):swaps(j)
        z=est((response(0,key=='swap')+response(1,key=='swap'))*.5)
        ans=dict(zip(['difference','middle','linear','nonlinear','path','residual','cumulant'],z))
        save('tilt'+key,ans)
        for a,x in ans.items():print(a,np.round(1e6*x,2).T,flush=True)
