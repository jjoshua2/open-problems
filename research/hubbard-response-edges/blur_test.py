"""Probe signs and penalties when averaging parameters in place of amplitudes."""
import numpy as np
from analyze import vectors,save
from joint import contrast,kernel,cost
from pathlib import Path

def trial(ly,seed,t):
    if isinstance(seed,tuple):
        return tuple(np.concatenate(v,axis=1) for v in zip(*(trial(ly,s,t) for s in seed)))
    k=f'{ly}_{seed}_'
    if seed==933:
        z=np.load(k+'fresh.npz')
        x,y,rows,m=[z[p] for p in ('x','y','rows','m')]
    else:
        z=np.load('runs.npz')
        x,y,rows,m=[z[k+p] for p in ('o','edge_o','edge_rows','edge_m')]
    a=np.load(f'blur{ly}.npz')[f'{seed}_{t}']
    n=a.shape[-2]
    x=x[...,:n,:];y=y[...,:n,:]
    def ratio(o,p):
        v,r=vectors(o)
        return vectors(p,r)[0].sum(-1,keepdims=True)/v.sum(-1,keepdims=True)
    f,g=ratio(x,a[:len(x)]),ratio(y,a[len(x):])
    k=kernel(x,y,rows,m,ly,range(n))
    b=cost(k,np.ones_like(f),np.ones_like(g))
    return b,cost(k,f,g),f[...,0]
if __name__=='__main__':
    out=[]
    for ly in (16,32):
        for p in (.125,-.125):
            for seed in (701,(735,791),933):
                b,v,f=trial(ly,seed,p)
                delta,se,leave=contrast((-1,b),(1,v))
                u=v.sum((0,1));h=b.sum((0,1))
                up=(u[0]+u[2]-u[3])/u[1]-h[0]/h[1]
                r=dict(ly=ly,seed='reused' if isinstance(seed,tuple) else seed,blur=p,delta=delta,se=se,
                      unsigned=up,worst_chain_deletion=leave,max_share=v[...,2].max()/u[2],negative_ratio_count=(f<0).sum())
                out.append(r)
                print(ly,p,r['seed'],round(delta*1.e6),round(se*1.e6),round(up*1.e6),round(r['max_share'],3),r['negative_ratio_count'])
    save('blur_test.csv',out)
