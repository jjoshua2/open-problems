"""Finite torus Parseval sums for the actual field and the uniform pair projection."""
import numpy as np, json
from pathlib import Path
from scipy.fft import rfftn
def measure(n,d,N,eps,cut,b=2.5):
    k=2*np.pi/(n*(np.pi if d==2 else 4*np.pi/3))**(1/d)
    u=np.arange(N)*2*np.pi/N;v=1-np.cos(u)
    l=(v+v**2/6+2*v**3/45)/k**2;s=np.sin(u)*(1+v/3+2*v**2/15)/k
    q=(np.fft.fftfreq(N)*N*k)**2
    t=sum(np.ix_(*([l]*d)))
    r=np.sqrt(2*t+eps**2);p=((1+b)/(1+b*r))**2/r
    if cut:p*=np.exp((-2/cut**2)*t)
    del r,t
    norm=0.
    for x in np.ix_(*([s]*d)):
        norm=norm+abs(rfftn(p*x,norm='forward'))**2
    del p
    K=sum(np.ix_(*([q]*(d-1)+[q[:N//2+1]])))
    count=np.full(N//2+1,2.);count[0]=count[-1]=1.
    def frac(h):
        x=h*count;return [x[K>m*m].sum()/x.sum() for m in (3.5,4.5,5.5)]
    return dict(field=frac(norm),gradient=frac(K*norm),pairKinetic=frac(K*norm**2),
                cuspSlope=(1+b)**2/eps/(1+b*eps)**2)
if __name__=='__main__':
    out={}
    for n,d,cut in [(74,2,0),(114,2,0),(54,3,0),(54,3,1.5)]:
        tag=str(n)+('d' if cut else '')
        out[tag]={}
        for eps in (.05,.3,.5):
            row=out[tag][str(eps)]={}
            for N in ([512,1024] if d==2 else ([160,256] if eps==.05 else [96,160])):
                row[str(N)]=m=measure(n,d,N,eps,cut)
            print(tag,eps,np.round([m[x][-1]*100 for x in ('field','gradient','pairKinetic')],5),flush=True)
    Path('spinfit/data/leakage.json').write_text(json.dumps(out,indent=1)+'\n')
