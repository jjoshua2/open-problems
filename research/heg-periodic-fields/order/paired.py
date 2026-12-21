"""Standardize exchange to the same geometry AND observed neighbor spin count."""
import numpy as np, json, sys
from exchange import kernel,probabilities
from cage import p,a,o,pack,loadcoords,root
from ring import compute
def ratio(z):
    x=np.vstack([z.sum(0),z.sum(0)-z])
    return x[:,2]/x.sum(1)
def run(tag):
    y=loadcoords(tag)
    n=(y.shape[2]-7)//2
    L=np.sqrt(n*np.pi)
    mat=compute(y[:,:,7:])[:,:,30:].sum(1)
    data={}
    rng=np.random.default_rng(773000+n)
    for sector in [2,4]:
        ms=p==sector
        groups=[ms&(a==1),ms&(a==0)&(o==0),ms&(o==1)] if sector==2 else [ms&(a==3),ms&(a==2)&(o==1),ms&(o==2)]
        R=np.column_stack([mat[:,g].sum(1) for g in groups])
        H=[]
        for r,row in zip(R,y):
            x=row[:,7:].reshape(-1,n,2)
            # Draw with replacement conditional on sector, uniform over (time,center).
            pts=[]
            for batch in range(10):
                i=rng.integers(len(x),size=4096)
                j=rng.integers(n,size=len(i));delta=x[i]-x[i,j][:,None,:]
                delta-=L*np.rint(delta/L)
                idx=np.argpartition((delta*delta).sum(-1),6,axis=1)[:,:7]
                choose=((idx<n//2)==(j[:,None]<n//2)).sum(1)==sector+1
                pts.extend(delta[choose][np.arange(choose.sum())[:,None],idx[choose]])
                if len(pts)>=384:break
            t=np.array(pts[:384])
            assert len(t)==384
            j=np.argsort((t*t).sum(2),axis=1)
            t=t[np.arange(len(t))[:,None],j]
            order=np.arctan2(t[:,1:,1],t[:,1:,0]).argsort(1)
            t[:,1:]=t[np.arange(len(t))[:,None],order+1]
            K=kernel(t,L,n)
            u=probabilities(K)
            probs=np.column_stack([u[:,g].sum(1) for g in groups])
            H.append(r.sum()*(probs/probs.sum(1,keepdims=True)).mean(0))
        est=ratio(np.array(H));actual=ratio(R)
        data['measured'+str(sector)]=actual
        data['exchange'+str(sector)]=est
        data['residual'+str(sector)]=actual-est
    for name in ('measured','exchange','residual'):
        data[name+'Gap']=data[name+'4']-data[name+'2']
    s=pack(data)
    print(tag,[(k,np.round(v,5)) for k,v in s.items() if 'Gap' in k or 'residual' in k],flush=True)
    (root/('paired'+tag+'.json')).write_text(json.dumps(s,indent=1))
if __name__=='__main__':
    for tag in sys.argv[1:]:run(tag)
