# SPDX-License-Identifier: Apache-2.0
"""Check kinetic and potential separately, and save signed reference inputs in bohr."""
import itertools
from pathlib import Path
import numpy as np
from scipy.special import erfc
from base21 import OUT,TMP,SRC,N,L,K,RS,sha,compact,Parent,eq,bank


def coulomb(x,alpha):
    # Include all images of all pairs, except i=j in the central cell.
    # Both signs of reciprocal vectors are present as well.
    def indices(n):
        return np.array(list(itertools.product(range(-n,n+1),repeat=2)))
    y=x%L
    r=np.linalg.norm((y[:,None,None]-y[None,:,None])+L*indices(4),axis=-1)
    r=r[r>0]
    k=indices(22)*2*np.pi/L
    k=k[(k**2).sum(1)>0]
    q=np.linalg.norm(k,axis=-1)
    rho2=abs(np.exp(1j*y@k.T).sum(0))**2
    H=.5*np.sum(erfc(alpha*r)/r)+np.pi/L**2*np.sum(erfc(q/(2*alpha))*rho2/q)
    H-=N*alpha/np.sqrt(np.pi)+np.sqrt(np.pi)*N*N/(L*L*alpha)
    return H*1.e6/(N*RS)


def points(key):
    X,rows,d=bank(key)
    x=X.reshape(-1,N,2)
    y=rows.reshape(len(x),-1)
    idx=np.r_[np.arange(8)*283,np.argmax(y[:,4]),np.argmax(abs(y[:,1]-np.median(y[:,1])))]
    p=x[idx]
    a=p[[0,1,-2]]
    perm=np.arange(N)
    perm[:2]=[1,0]
    wrap=a.copy()
    wrap[:,5,1]+=L
    return np.concatenate([p,a[:,perm],a+np.array([3.15,-5.83]),wrap])


def check(s,x,evaluate,key):
    z,e,T=evaluate(x)
    assert z.shape==(len(x),5+2*N)
    for j,i in enumerate([0,1,8]):
        for k in (10,13,16):
            eq(z[k+j,1],z[i,1]*(-1 if k==10 else 1))
            eq(z[k+j,0],z[i,0])
            eq(e[k+j],e[i],.001)
            eq(T[k+j],T[i],.001)
    eq(z[:,5:].reshape(-1,N,2).sum(1),0.)
    v=np.array([[coulomb(y,alpha) for y in x] for alpha in (.53,.83)])
    eq(v[0],v[1],2.e-8)
    eq(e-T,v[0],.0001)
    # Apply the five point stencil to signed psi/psi(center), never log |psi|.
    off=np.eye(N*2).reshape(1,2*N,N,2)*np.array([-2,-1,1,2])[:,None,None,None]
    rows=[]
    for h in (.002,.0008,.0004):
        g,t=[],[]
        for i,y in enumerate(x[:10]):
            a=s.log(y+h*off.reshape(-1,N,2))
            l,m,p,q=(np.exp(a[:,0]-z[i,0])*a[:,1]*z[i,1]).reshape(4,-1)
            g.append((l-8*m+8*p-q)/(12*h))
            t.append(-K*np.sum(-l+16*m-30+16*p-q)/(12*h*h))
        err=np.array(t)-T[:10]
        dg=abs(np.array(g)-z[:10,5:]).max(1)
        rows.append(dict(step=h,gradMax=dg,Terror=err))
        print(key,h,dg.max(),abs(err).max(),flush=True)
    res=dict(stencils=rows,potentialMax=abs(e-T-v[0]).max(),splitMax=abs(v[0]-v[1]).max(),
             kinetic=T,energy=e,ids=s.ids,totalGradient=abs(z[:,5:].reshape(-1,N,2).sum(1)).max())
    compact(OUT/(key+'check.json'),res)
    assert np.max(rows[-1]['gradMax'])<.0001 and np.max(abs(rows[-1]['Terror']))<.05
    np.savez(OUT/(key+'ref.npz'),x=RS*x.reshape(len(x),-1),
             logpsi=z[:,0]+1j*np.pi*(z[:,1]<0),grad=z[:,5:]/RS,T=T)


def train_receipt():
    with np.load(TMP/'P/train.npz',allow_pickle=False) as f:
        item=dict(rawLog=f['log'],note='training data only, use fresh draws for energies',
                  start=sha(OUT/'carry.npz'),trained=sha(OUT/'rounds.npz'),evaluator=sha(SRC/'state.py'),
                  source=sha(TMP/'source.sha256'),args=dict(iters=60,walkers=2048,seed=21030))
    compact(OUT/'optimization.json',item)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    if (TMP/'P/train.npz').exists():
        train_receipt()
    s=Parent()
    check(s,points('pilot1'),s.evaluate,'rounds')
