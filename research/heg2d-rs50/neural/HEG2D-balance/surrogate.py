# SPDX-License-Identifier: Apache-2.0
"""Fit a cheap, frozen log-density for reversible proposals, using archived samples."""
from pathlib import Path
import numpy as np
from numba import njit
root=Path('balance')
# Minimum-image radial features and a Gram matrix of neighbor displacements.
@njit(cache=True,fastmath=True)
def basis(x):
    f=np.zeros(12+21+6)
    g=np.zeros((6,52))
    for i in range(1,26):
        for j in range(i):
            dx=x[i,0]-x[j,0]
            dy=x[i,1]-x[j,1]
            dx-=np.rint(dx);dy-=np.rint(dy)
            r=dx*dx+dy*dy
            v=np.exp(-12*r)
            for b in range(6):
                f[b]+=v
                f[b+6]+=v if (i>=13)==(j>=13) else -v
                g[b,2*i]+=v*dx;g[b,2*i+1]+=v*dy
                g[b,2*j]-=v*dx;g[b,2*j+1]-=v*dy
                f[33+b]+=v*r
                v*=v
    k=12
    for a in range(6):
        for b in range(a,6):
            f[k]=np.dot(g[a],g[b])
            k+=1
    return f

def load_training(s):
    a=np.load((Path('path') if s<647000 else Path('laws'))/f'{s}.npz')
    d=np.load(f'laws/arms{s}.npz')
    y=a['a'].reshape(-1,106)
    x=y[:,2:54].reshape(-1,26,2)
    base=a['extra'].ravel()+y[:,1]
    trial=base+d['wide5'][:,:,0].ravel()
    compact=base+d['base'][:,:,0].ravel()
    labels=np.c_[trial,np.logaddexp(compact,trial+10.295)]
    return np.array([basis(z) for z in x]),labels

if __name__=='__main__':
    X,Y=map(np.vstack,zip(*[load_training(s) for s in (646311,646312,647011,647012)]))
    Z,Q=load_training(647114)
    mean=X.mean(0);scale=X.std(0)
    x=(X-mean)/scale
    reg=1.e-5
    A=np.linalg.solve(x.T@x+len(x)*reg*np.eye(x.shape[1]),x.T@(Y-Y.mean(0)))/scale[:,None]
    intercept=Y.mean(0)-mean@A
    print('Archived holdout SD before and after',Q.std(0),(Q-Z@A).std(0),flush=True)
    np.savez(root/'guide.npz',A=A,intercept=intercept)
