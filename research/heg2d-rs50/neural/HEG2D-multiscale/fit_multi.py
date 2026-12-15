# SPDX-License-Identifier: Apache-2.0
"""Accumulate exact empirical first and second variations without storing large tensors."""
from multi import *
import sys
def run(arg):
    s,stage=arg
    row=data(s)
    if stage=='next':row=parts(row,lambda z:advance(z,base),80)
    x,u,v,e,w,log=row
    wt=np.exp(log-log.max())
    wt/=wt.sum()
    e=e-wt@e
    H=np.zeros((2*M,2*M))
    f=[];a0=[];c0=[]
    for i in range(0,len(x),12):
        sl=slice(i,i+12)
        a,b,c,d=deriv(block(row,sl))
        ww=wt[sl]
        H+=np.einsum('n,nij->ij',ww,d)+np.einsum('n,nij->ij',ww*e[sl],b)
        a0.append(a)
        c0.append(c)
    a=np.concatenate(a0)
    c=np.concatenate(c0)
    S=(wt@a)[:M]/2
    a-=wt@a
    f=(len(x)*wt[:,None])*(c+e[:,None]*a)
    cross=(wt*c.T)@a
    H+=cross+cross.T+((wt*e)*a.T)@a
    result=dict(forces=f.reshape(24,400,2*M).mean(1),h=H,cov=(wt*a.T)@a,S=S)
    if stage=='full':
        ref=np.load(old/f'powerfit{s}.npz')
        ix=np.r_[0:17,M:M+17]
        for k in ('forces','h','cov'):
            q=result[k][:,ix] if k=='forces' else result[k][np.ix_(ix,ix)]
            np.testing.assert_allclose(q,ref[k],atol=2.e-8,rtol=1.e-9)
    np.savez(root/f'{stage}{s}.npz',**result)
    print(s,stage,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(5) as pool:list(pool.map(run,[(s,k) for k in sys.argv[1:] for s in trainids]))
