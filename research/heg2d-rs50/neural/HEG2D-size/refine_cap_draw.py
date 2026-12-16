# SPDX-License-Identifier: Apache-2.0
"""Additional small check on the repaired neural checkpoint at radius 50."""
from sample26 import params,draw,np,src,hashlib,b,nb,nn,njit,prange,L
from energy26 import capped,field
@njit(cache=True,parallel=True)
def evaluate(y,par):
    u,c,p,w,bb,a,bc,coeff=par
    out=np.empty((len(y),106))
    s=1e6/(2*26*L**2)
    for i in prange(len(y)):
        x=y[i,:52].copy().reshape(26,2)
        kin,_,g,_=nb.kinetic_with_grad(x,u,c,p,bc)
        h,lap,_=nn.corr_derivs(x,w,bb,a)
        val=b.potential(x)/(L*26)
        _,f,t=capped(field(x,c,coeff),4.)
        out[i,0]=1e6*(kin+val)-s*(lap+t+2*g@(h+f)+(h+f)@(h+f))
        out[i,1]=val
        out[i,2:54]=x.ravel()
        out[i,54:]=g+h+f
    return out
if __name__=='__main__':
    par=params()
    ans,rates=draw(par,1781200,1.,24,80,4800,64)
    assert np.isfinite(ans).all()
    print('sampled',rates.mean(0),flush=True)
    z=evaluate(ans.reshape(-1,55),par).reshape(24,80,106)
    assert np.isfinite(z).all()
    np.savez_compressed('refine26/capped.npz',rows=z,rates=rates,seed=1781200,
                        sha=hashlib.sha256(src.read_bytes()).hexdigest(),log=ans[:,:,53])
    print('evaluated',z[:,:,0].mean(),flush=True)
