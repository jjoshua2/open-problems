# SPDX-License-Identifier: Apache-2.0
import numpy as np
from pathlib import Path
def unpack(z):
    K=np.zeros((*z.shape[:2],13,13))
    i,j=np.triu_indices(13)
    K[:,:,i,j]=K[:,:,j,i]=z[:,:,28:]
    return z[:,:,0],z[:,:,1],z[:,:,2:15],z[:,:,15:28],K
def evaluate(row,a):
    l,e,F,M,K=row
    return np.stack([l+2*F@a,e+M@a+(K@a)@a],axis=-1)

P,Q,A,As,S,X,C,*R=np.eye(13)
T=Q-A
ref=P+Q
def weigh(y):
    w=np.exp(y-y.max())
    return w/w.sum()
def stats(row,a):
    l,e=evaluate(row,a).transpose(2,0,1)
    w=weigh(l)
    mu=(w*e).sum()
    wc=w.sum(1)
    return mu,w*w.size*(e-mu),(mu-(w*e).sum(1))/(1-wc),1/(w.size*(w*w).sum()),w.max(),wc.max()
def contrast(c,d):
    def se(x):
        return x.std(ddof=1)/np.sqrt(x.size)
    z=c[1]-d[1]
    loo=c[2]-d[2]
    err=max((len(loo)-1)*se(loo),*(se(z.reshape(-1,k).mean(1)) for k in (5,10,20,40)))
    return np.array([c[0]-d[0],err,c[3],c[4],c[5]])
def load():
    return {p.stem:unpack(np.load(p)['z']) for p in sorted(Path('series').glob('*.npz'))}
