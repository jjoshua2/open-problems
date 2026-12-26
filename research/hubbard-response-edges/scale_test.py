"""Direct original and alternate smoothing legs. Only the scalar offset is profiled on 701."""
import numpy as np
from joint import data,contrast,kernel,cost
from analyze import save,vectors
import sys

def get(ly,seed,a,b):
    if isinstance(seed,tuple):
        return tuple(np.concatenate(v,axis=1) for v in zip(*(get(ly,s,a,b) for s in seed)))
    name=f'{ly}_{seed}_'
    raw=np.load(f'smooth{ly}.npz')
    if seed==933:
        z=np.load(name+'fresh.npz')
        x,y,rows,m=[z[k] for k in ['x','y','rows','m']]
        old=raw['933_0.4_0.4']
    else:
        z=np.load('runs.npz')
        x,y,rows,m=[z[name+k] for k in ['o','edge_o','edge_rows','edge_m']]
        u=np.load(f'ratio{ly}.npz')
        old=np.concatenate([u[name+'cx'],u[name+'cy']])
    changed=raw[f'{seed}_{a}_{b}']
    n=changed.shape[-1]
    return x[...,:n,:],y[...,:n,:],rows,m,old[:len(x)],old[len(x):],changed[:len(x)],changed[len(x):]

def study(ly,seed,a,b):
    x,y,r,m,old,oldy,new,newy=get(ly,seed,a,b)
    k=kernel(x,y,r,m,ly,range(x.shape[-2]))
    def ratio(o,c,z):
        v,_=vectors(o)
        return (v*(z/c)).sum(-1,keepdims=True)/v.sum(-1,keepdims=True)
    parent=cost(k,np.ones_like(old),np.ones_like(oldy))
    bx=ratio(x,old,1.);by=ratio(y,oldy,1.)
    sx=ratio(x,old,new);sy=ratio(y,oldy,newy)
    offset=np.median((old-new)[...,0])
    def at(e):return cost(k,sx+e*bx,sy+e*by)
    return parent,at,offset

def run(ly):
    rows=[]
    for a,b in [(.37,.37),(.43,.43),(.37,.43),(.43,.37)]:
        parent,at,mid=study(ly,701,a,b)
        q0,p,m=[at(mid+i).sum((0,1)) for i in [0.,1.,-1.]]
        grid=np.arange(-200,201)*.001
        n,w,u,c=(q0+grid[:,None]*(p-m)/2+grid[:,None]**2*((p+m)/2-q0)).T
        off=mid+grid[((n+.5*(u-c))/w).argmin()]
        for seed in (701,(735,791),933):
            base,func,_=study(ly,seed,a,b)
            v=func(off)
            d,se,worst=contrast((-1,base),(1,v))
            n,w,u,c=v.sum((0,1))
            z=base.sum((0,1))
            out=dict(ly=ly,g_time=a,b_time=b,c0_increment=off,seed='reused' if isinstance(seed,tuple) else seed,
                    delta=d,se=se,worst_delete=worst,unsigned=(n+u-c)/w-z[0]/z[1],max_edge_share=v[...,2].max()/u)
            rows.append(out)
            print(ly,a,b,out['seed'],round(off,4),round(d*1e6),round(se*1e6),round(out['unsigned']*1e6),round(out['max_edge_share'],2))
    return rows
if __name__=='__main__':
    table=[]
    for ly in map(int,sys.argv[1:] or [16,32]):table.extend(run(ly))
    if len(sys.argv)==1:save('scale_test.csv',table)
