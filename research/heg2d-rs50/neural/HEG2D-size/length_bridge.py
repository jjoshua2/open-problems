# SPDX-License-Identifier: Apache-2.0
"""Rescore all checkpoints on common moving-node mixtures."""
from length_fit import arms,folder,assign,initial,np,sys,batch,pressure
from first_bridge import bridge,pack,logs,L
from first_score import potentials,logsumexp
from arc_density import coefficients
from functools import lru_cache
runs={'a':(50,2500100),'b':(50,2500200),'c':(42,2500300),'d':(42,2500400)}
steps=[120,64,24]
keys=[a+str(j) for a in arms for j in range(2)]
guide=['ref']+[k+'_120' for k in keys]
labels=['ref']+[f'{k}_{s}' for s in steps for k in keys]
@lru_cache(None)
def path(k):return np.load(folder/(k+'.npz'))['path']
def at(label,r):
    state=initial('warm')
    if label!='ref':
        k,s=label.split('_')
        i=int(s)
        assign(state,path(k)[i-7:i+1].mean(0))
    _,c,p,w,bb,a,bc,k=state
    t=np.sqrt(r/50)
    return coefficients(r/50)[0],c,p*t,w,bb,a*t,bc,k*t
def sample(key):
    r,seed=runs[key]
    m=pack([at(k,r) for k in guide])
    a,rates=bridge(m,seed,2)
    assert np.isfinite(a).all() and rates[:,:,0].min()>0
    np.savez_compressed(folder/(key+'.npz'),x=a,rates=rates,offset=m[-1],seed=seed,r=r)
    print(key,'sampled',flush=True)
def source(key,i):
    r,seed=runs[key]
    with np.load(folder/(key+'.npz')) as d:
        assert d['seed']==seed and d['r']==r
        a=d['x'][i].reshape(-1,53)
        return r,a[:,:52].reshape(-1,26,2).copy(),a[:,52],d['rates'][i],d['offset']
def evaluate(key,i):
    r,x,q,_,off=source(key,i)
    p=potentials(x)
    s=r/50
    W,E,G,P=[],[],[],[]
    for k in labels:
        a=at(k,r)
        e,_,g=batch(x,a)
        E.append(1e6*((e-p)/s**2+p/s))
        W.append(2*logs(x,a)-q)
        P.append(pressure(a,x[::80]))
        if k in guide:G.append(g)
    n=len(guide)
    z=np.stack([W,E],axis=-1).reshape(len(labels),24,80,2)
    t=np.stack(W[:n])-2*off[:,None]
    diff=abs(logsumexp(t,axis=0)).max()
    assert diff<1e-7
    w=np.exp(t)
    g=np.stack(G)
    # Evaluate the pointwise gradient variance about the mixture mean.
    v=g-np.einsum('ij,ijk->jk',w,g)[None,:,:]
    variance=(w*np.sum(v*v,2)).sum(0)
    prop=(w*np.stack(E[:n])).sum(0)-1e6/(52*(s*L)**2)*variance
    np.savez_compressed(folder/f'{key}{i}.npz',labels=labels,z=z,pressure=P,diff=diff,proposal=prop.reshape(24,80))
    print(key,i,'evaluated',flush=True)
if __name__=='__main__':
    for k in (sys.argv[2:] or runs):
        if sys.argv[1]=='draw':sample(k)
        for i in (1,0):evaluate(k,i)
