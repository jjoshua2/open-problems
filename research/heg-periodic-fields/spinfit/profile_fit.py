"""Frozen path uses training metric projection. Find lambda by a one-dimensional solve."""
from run import *
from scipy.optimize import minimize_scalar
def profile(id):
    a=initcase(id);data=dataset(a);h=split(data,0);c=h[1].mean((0,1))
    rows=get('refine'+id)['rows']
    out={}
    for key in (['P05','P30','P50','B30','B50'] if a.d==2 else ['D45','D50','P05','P30','P50','B50']):
        t=np.array(rows[key+'zero']['t']);d=(np.array(rows[key+'fix']['t'])-t)/.58
        # Store just six inner products once. Scan all lambdas without evaluating the wavefunction again.
        U=np.stack([a.t,t,d],axis=1);F=(data[1]-c)@U;Q=U.T@(data[2]@U)
        w0=a.offset+a.t@c
        def path(lam,half,details=False):
            x,y,z=np.moveaxis(split((F,),half)[0],2,0)
            q,e=split((Q,data[0]),half);x=x+w0;y=y+w0+lam*z
            w=np.exp(2*(np.arcsinh(y)-np.arcsinh(x)))
            v=1/np.hypot(1.,x);u=1/np.hypot(1.,y)
            h=v*v*q[:,:,0,0]+u*u*(q[:,:,1,1]+2*lam*q[:,:,1,2]+lam**2*q[:,:,2,2])-2*u*v*(q[:,:,0,1]+lam*q[:,:,0,2])
            gain=leave(e)-leave(w*(e+h))/leave(w)
            if details:return gain,w.mean()**2/np.mean(w*w)
            return -gain[0]
        opt=minimize_scalar(lambda x:path(x,0),method='bounded',bounds=(-.2,1.25)).x
        e,ess=path(opt,1,True);fix,_=path(.58,1,True);baseline,_=path(0.,1,True)
        rad=.001;curv=(path(opt+rad,0)+path(opt-rad,0)-2*path(opt,0))/rad**2/2
        projected=Q[:,:,2,2].mean();bare=data[2][:,:,a.raw[key],a.raw[key]].mean()
        u=t+opt*d
        out[key]=dict(opt=opt,train=-path(opt,0),gain=err(e),ess=ess,overZero=err(e-baseline),over58=err(e-fix),
            curvature=curv,projected=projected,bare=bare,t=u,offset=w0-u@c)
        print(id,key,'lambda, gain, extra vs .58, K, metric fraction',np.round([opt,*err(e),*err(e-fix),curv,projected/bare],4),flush=True)
    put('path'+id,out)
if __name__=='__main__':
    for id in sys.argv[1:]:profile(id)
