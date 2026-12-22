"""Projected spiral with iterated transport. Compute longitudinal spin structure factor in singlet."""
from singlet import *
from train import angles
def dense(x,cell,q,t,exact=False):
    n=x.shape[-1]//2;theta,J=angles(x,cell,q,t)
    c=np.cos(theta);s=np.sin(theta)
    g=angular(n,exact);beta=1/(n+1)
    z=g[:,0,None]+1j*(s[:,None]*g[:,1,None]+c[:,None]*g[:,2,None])
    w=z.prod(2)*g[:,3]
    b=1/z;v=b*(c[:,None]*g[:,1,None]-s[:,None]*g[:,2,None])
    D=J@J.transpose(0,2,1)
    def bil(p):return ((p@D)*p).sum(2)
    h=((1+beta)*(b*b*D.diagonal(axis1=1,axis2=2)[:,None]).sum(2)-beta*bil(b)-bil(v))*.25
    # sigma_i.sigma_j=2 Pij-I. The two-spin minor is sin^2((theta_i-theta_j)/2).
    def spin(k):
        f=np.exp(1j*(x.reshape(len(x),n,2)@k))
        def rho(u):
            return (u*f[:,None]).sum(2)*(u*f.conj()[:,None]).sum(2)
        return (abs(f.sum(1))[:,None]**2+2*n-(1+beta)*(rho(b)-rho(b*c[:,None])-rho(b*s[:,None])))/(3*n*n)
    a=np.stack([w,w*h,w*spin(q),w*spin(q*0)],2).sum(1).real
    a*=np.exp(gammaln(n/2+1.5)-gammaln(1.5)-gammaln(n/2+2))
    return a
def run(key):
    n=64 if key=='FM32' else 128
    cell=8*fc.a if n==64 else fc.L;q=2*np.pi*np.linalg.inv(cell.T)[1]
    y=bank('race'+key);y=y[len(y)//2:] if n==64 else y
    x=y[:,:,7:].reshape(-1,2*n);K=5.e5/n/32**2
    t=np.array(load('training')['history'][-1]['t'])
    sample=x[::max(len(x)//4,1)][:4]
    a=dense(sample,cell,q,t,True);b=dense(sample,cell,q,t)
    diff=abs(a-b).max(0)/a[:,0].mean()
    assert max(diff)<.00001,diff
    z=np.array(load('motionFM32')['t'])
    alt=dense(sample,cell,q,z[1:]);match=abs(alt[:,:2]-evaluate(sample,cell,q,z)[:,:2]).max()
    assert match<1.e-9,match
    out=np.concatenate([dense(x[i:i+32],cell,q,t) for i in range(0,len(x),32)]).reshape(*y.shape[:2],4)
    w,b,h,s=out.transpose(2,0,1)
    assert w.min()>0 and max(abs(s/w).ravel())<1.e-7
    e=y[:,:,5];E=leave(w*e+K*b)/leave(w)
    r=np.load(cache/('s0'+key+'.npy'));ew=leave(r[:,:,0]*e+K*r[:,:,1])/leave(r[:,:,0])
    meta=dict(t=t,q=q,exact=diff,match=match,zero=abs(s/w).max(),ess=w.mean()**2/(w*w).mean(),E=err(E),
              kinetic=err(K*leave(b)/leave(w)),cost=err(E-leave(e)),gain=err(ew-E),spin=err(leave(h)/leave(w)))
    print(key,meta,flush=True);save('deep'+key,meta);np.save(cache/('deep'+key),out)
if __name__=='__main__':
    for key in sys.argv[1:]:run(key)
