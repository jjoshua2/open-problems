"""One-axis kinetic proxy. No proxy values enter the reported total energies."""
from jointlock import *
import bccspin as bb
def estimate(a,J):
    n=a.shape[1]
    # Ignore the common-angle mode, which the true singlet annihilates.
    H=J-J.mean(1,keepdims=True)
    D=H@H.transpose(0,2,1)
    angle=.5*np.angle(np.exp(2j*a).mean(1))
    u=a-angle[:,None]
    p=(np.arange(n+1)+.125)*np.pi/(n+1)
    z=np.cos(p)[None,:,None]+1j*np.sin(p)[None,:,None]*np.cos(u)[:,None]
    v=np.sin(p)[None,:,None]*np.sin(u)[:,None]/z
    w=z.prod(2);h=((z.conj()/z+v*v)*D.diagonal(axis1=1,axis2=2)[:,None]).sum(2)-((v@D)*v).sum(2)
    return (w*h).real.sum(1)/w.real.sum(1)/4
def run_case(k):
    if k=='bcc54':
        x=bank(k)[:,::77,7:].reshape(-1,162);t=readout('fitbcc')['history'][-1];q=bb.q
        def ev(xx):
            a,g,u,d=bb.model(xx,t['t']);return 3*(a+t['lam']*u),3*(g+t['lam']*d)
    else:
        t=np.array(readout('train1')['p']);q=np.pi*np.linalg.inv(fc.a.T)[0]
        if k=='hexWCfm0':
            from three import L
            q=np.array([1.,-1.])@np.linalg.inv(fc.a.T)*2*np.pi/3
            x=bank(k)[:,::39,7:].reshape(-1,216)
        else:
            n,L,_=geom(k);x=bank('race'+k)[:,::39,7:].reshape(-1,256)
        def ev(xx):return one(xx,L,q,t)
    vals=[]
    for i in range(0,len(x),8):
        xx=x[i:i+8];a,g=ev(xx)
        v,_=spin(xx,q,a,g,True)
        vals.append(np.c_[v[:,1]/v[:,0],estimate(a,g),np.sum(g*g,(1,2))*.25])
    exact,est,raw=np.concatenate(vals).T
    return dict(count=len(x),meanRatio=est.mean()/exact.mean(),relativeMae=abs(exact-est).mean()/exact.mean(),
                rawRatio=raw.mean()/exact.mean(),rawRelativeMae=abs(exact-raw).mean()/exact.mean(),corr=np.corrcoef(exact,est)[0,1])
if __name__=='__main__':
    out={}
    for k in ['bcc54','LWCfm0','LWCfm1','hexWCfm0']:
        out[k]=run_case(k);print(k,out[k],flush=True)
    store('axis',out)
