"""Explore cheap scalar-response multipliers. Fit one coefficient on seed 701."""
import numpy as np
from joint import kernel,STATES,contrast,cost
from analyze import vectors,save,paired

def features(o,r):
    v,_=vectors(o)
    den=v.sum(-1)
    t=(v-v/r).sum(-1)/den
    q=((v-v/r)**2).sum(-1)
    return {'slope':np.tanh(t/.4),'square':np.tanh(t*t/.16),
            'cubic':np.tanh((t/.45)**3),'quartic':np.tanh((t/.45)**4),
            'rms':np.tanh(q/.16),'coherence':den**2/v.shape[-1]}

def groups(ly,seed):
    if isinstance(seed,tuple):
        a,b=[groups(ly,s) for s in seed]
        return {k:tuple(np.concatenate([x,y],axis=1) for x,y in zip(a[k],b[k])) for k in a}
    z=np.load('runs.npz')
    c=np.load(f'ratio{ly}.npz')
    k=f'{ly}_{seed}_'
    rows,m,y=[z[k+'edge_'+s] for s in ['rows','m','o']]
    x=z[k+'o'][...,:y.shape[2],:]
    fx=features(x,c[k+'cx'])
    fy=features(y,c[k+'cy'])
    ker=kernel(x,y,rows,m,ly,range(x.shape[-2]))
    ans={}
    for label in fx:
        if ly==32 and label=='coherence':continue
        def step(a):return cost(ker,1+a*fx[label][...,None],1+a*fy[label][...,None])
        b=step(0);p=step(1);n=step(-1)
        ans[label]=(b,(p-n)/2,(p+n)/2-b)
    return ans

def report(ly):
    tr=groups(ly,701)
    a,b=[groups(ly,s) for s in [735,791]]
    out=[]
    for k,(base,l,q) in tr.items():
        grid=np.arange(-150,151)*.001
        z=np.array([base,l,q]).sum((1,2))
        n,w,u,c=(z[0]+grid[:,None]*z[1]+grid[:,None]**2*z[2]).T
        step=grid[((n+u-c)/w).argmin()]
        for seed,data in [(701,(base,l,q)),(735,a[k]),(791,b[k]),('reused',tuple(np.concatenate([x,y],1) for x,y in zip(a[k],b[k])))]:
            m,h,j=data
            r=m+h*step+j*step**2
            d,se,_=contrast((-1,m),(1,r))
            upper=(r[...,0]+r[...,2]-r[...,3]).sum()/r[...,1].sum()-m[...,0].sum()/m[...,1].sum()
            out.append(dict(ly=ly,feature=k,alpha=step,seed=seed,delta=d,se=se,unsigned=upper))
            if seed in [701,'reused']:print(ly,k,seed,round(step,3),round(1e6*d,1),round(1e6*se,1),round(1e6*upper,1))
    return out
if __name__=='__main__':
    save('curvature.csv',report(16)+report(32))
