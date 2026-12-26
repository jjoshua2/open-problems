"""Can cheap partial sums predict the missing stripe amplitudes? Fit without any energy labels."""
import numpy as np
from joint import STATES,data,kernel,cost,contrast,local
from windows import source
from analyze import vectors,save

def design(o,tag):
    v,_=vectors(o)
    idx,t={'even':([0,2,4,6],np.ones(4)),'two':([0,1],np.ones(2)),
           'root2':([0,1,2],np.array([1.,2**.5,1.]))}[tag]
    u=np.stack([np.roll(v,-b,-1) for b in idx],axis=-1)
    x=(u@t)/t.sum()
    target=v.mean(-1,keepdims=True)
    a=u/np.sqrt((u*u).sum(-1,keepdims=True))
    basis=[np.ones_like(x)]
    if tag=='even':
        z=np.fft.rfft(a,axis=-1)/2
        r=z[...,1]
        p=abs(r)**2;q=z[...,2].real**2
        basis.extend([p,q,p*p,q*q,p*q,(r**4).real,(r**2).real*z[...,2].real*z[...,0].real])
    if tag=='two':
        q=.5*(a[...,0]-a[...,1])**2
        basis.extend([q,q**2,q**3])
    if tag=='root2':
        e=(a[...,0]+a[...,2]-2*a[...,1])/np.sqrt(6)
        q=(a[...,0]-a[...,2])**2/2
        p=e*a.sum(-1)/np.sqrt(3)
        basis.extend([p,q,e*e,p*q,q*q,p*p])
    return x,target,np.stack(basis,-1),dict(zip(idx,t))

def fit(o,tag):
    x,y,b,_=design(o,tag)
    h=(x[...,None]*b).reshape(-1,b.shape[-1])
    target=np.broadcast_to(y,x.shape).ravel()
    cov=h.T@h
    w=np.linalg.solve(cov+1.e-4*cov[0,0]*np.eye(len(cov)),h.T@target)
    # Overall scale drops out of a variational energy. Cap the fractional change.
    return w/w[0]

def predict(o,tag,w):
    x,y,b,shifts=design(o,tag)
    f=1+.10*np.tanh((b@w-1)/.10)
    def leak(r):
        return 1.-(r*y).mean()**2/((r*r).mean()*(y*y).mean())
    return f,leak(x),leak(f*x),shifts

def run(ly,tag):
    w=fit(source(ly,701),tag)
    out=[]
    for seed in [(735,791),933]:
        x,y,r,m=data(ly,seed)
        f,p0,p1,shifts=predict(x,tag,w)
        fy=predict(y,tag,w)[0]
        k=kernel(x,y,r,m,ly,shifts)
        base=local(k,ly,0.)
        candidate=cost(k,f,fy)
        d,se,_=contrast((-1,base),(1,candidate))
        host=local(kernel(x,y,r,m,ly,STATES['eight' if ly==16 else 'one']),ly,0.)
        v,s,_=contrast((-1,host),(1,candidate))
        out.append(dict(ly=ly,partial=tag,seed='reused' if isinstance(seed,tuple) else seed,
                    coefficients=' '.join('%.12g'%q for q in w),leak_before=p0,leak_after=p1,
                    delta=d,se=se,vs_PR=v,vs_PR_se=s))
        print(ly,tag,seed,round(p0,6),round(p1,6),round(100*(1-p1/p0),2),*[round(a*1.e6,1) for a in (d,se,v,s)])
    return out
if __name__=='__main__':
    save('distill.csv',[x for ly in (16,32) for tag in ('even','two','root2') for x in run(ly,tag)])
