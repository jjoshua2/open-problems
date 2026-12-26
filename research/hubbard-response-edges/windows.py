"""Low-cost shift sums from a cyclic eight-by-eight generalized eigenproblem."""
import numpy as np
from itertools import combinations
from analyze import vectors,save
from joint import contrast
from pathlib import Path

def matrices(o):
    v,_=vectors(o)
    h=v*o[...,2]
    def corr(u):
        r=np.stack([(v*np.roll(u,i,-1)).sum(-1) for i in range(8)],-1)
        s=np.arange(8)
        a=r[...,(s[:,None]-s)%8]
        return (a+a.swapaxes(-2,-1))/2
    return np.stack([corr(h),corr(v)],axis=2)

def solve(m,n):
    a,b=m.mean((0,1))
    best=None
    for others in combinations(range(1,8),n-1):
        idx=(0,*others)
        s=np.ix_(idx,idx)
        inv=np.linalg.inv(np.linalg.cholesky(b[s]))
        w,u=np.linalg.eigh(inv@a[s]@inv.T)
        t=np.zeros(8)
        t[list(idx)]=inv.T@u[:,0]
        t/=t[np.argmax(abs(t))]
        # Disallow negative lobes and prefer a canonical support for ties.
        if t.min()<-1.e-9:continue
        if best is None or w[0]<best[0]-1.e-12: best=(w[0],t/t.sum())
    return None if best is None else best[1]

def evaluate(m,t):return np.einsum('...ij,i,j->...',m,t,t)

def source(ly,seed):
    if isinstance(seed,tuple):return np.concatenate([source(ly,s) for s in seed],1)
    if seed==933:return np.load(f'{ly}_933_fresh.npz')['x']
    k=f'{ly}_{seed}'
    if ly==32 and seed!=701:return np.load('translations.npz')[k]
    return np.load('runs.npz')[k+'_o']

def run(ly):
    seeds=[701,(735,791)]
    if Path(f'{ly}_933_fresh.npz').exists():seeds.append(933)
    data={str(s) if isinstance(s,int) else 'reused':matrices(source(ly,s)) for s in seeds}
    tests={'single':[1], 'adjacent':[1,1], 'triangle':[1,2,1], 'root2':[1,2**.5,1], 'product':[1,1+2**.5,1+2**.5,1], 'even':[1,0,1,0,1,0,1],'eight':[1]*8}
    for k in range(2,8):
        t=solve(data['701'],k)
        if t is not None:tests[f'fit{k}']=t
    table=[]
    for key,t in tests.items():
        t=np.pad(np.asarray(t,dtype=float),(0,8-len(t)))/sum(t)
        for seed,m in data.items():
            r=evaluate(m,t)
            out=dict(ly=ly,state=key,seed=seed,weights=' '.join('%.10g'%i for i in t))
            for name,p in [('single',[1]),('adjacent',[1,1]),('eight',[1]*8)]:
                b=evaluate(m,np.pad(p,(0,8-len(p)))/sum(p))
                d,se,_=contrast((-1,b),(1,r))
                out[name]=d;out[name+'_se']=se
            if seed=='reused':print(ly,key,t.round(3),*[round(out[n]*1e6,1) for n in ['single','single_se','adjacent','adjacent_se','eight','eight_se']])
            table.append(out)
    return table
if __name__=='__main__':
    save('windows.csv',run(16)+run(32))
