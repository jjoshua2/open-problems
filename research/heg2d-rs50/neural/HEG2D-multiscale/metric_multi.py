# SPDX-License-Identifier: Apache-2.0
"""Independent Gram matrix of charge and spin gradients for the static sum rule."""
from multi import *
def collect(s):
    z=data(s)
    for stage in ('full','next'):
        if stage=='next':z=parts(z,lambda row:advance(row,base),100)
        x,u,v,e,w,log=z
        wt=np.exp(log-log.max());wt/=wt.sum()
        K=np.zeros((M,M))
        avg=np.zeros(M)
        for i in range(0,len(x),100):
            sl=slice(i,i+100)
            f,g,_,_=fields(x[sl],v[sl],np.zeros(M))
            b=(np.sqrt(wt[sl,None,None])*g).transpose(0,2,1).reshape(-1,M)
            K+=b.T@b
            avg+=wt[sl]@f
        np.savez(root/f'gram_{stage}{s}.npz',K=K,S=avg,scale=scale,modes=modes)
        print(s,stage,flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(3) as pool:list(pool.map(collect,trainids))
