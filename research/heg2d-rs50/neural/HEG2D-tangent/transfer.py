# SPDX-License-Identifier: Apache-2.0
"""Whole-state extrapolation from one anchor, fixing the fractional determinant."""
from base import *
from math import comb

new=['21_P_21_0_25','26_P_13_13_25','21_P_21_0_30','26_P_13_13_30']
def anchor(k):
    return k.rsplit('_',1)[0]+'_15'

def transferred(k,beta=.5):
    source=anchor(k)
    n,r,up,L=box(source)
    t=dims(k)[1]/r
    q=t**beta
    p=params(source)
    z={'p':p['p']*q}
    for spin,gamma in [('par',1/3),('anti',1.)]:
        key='eta_'+spin
        z[key]=p[key]*t**(-np.arange(3,11,dtype=float))
        key='u_'+spin
        free=p[key]
        # t*R cusp with R in the source box. xi=2R/L.
        # U = (xi-1)^3 sum c_j xi^j. Contact complement R(1-xi)^10.
        a=free*(L/2)**np.r_[3,5:12]
        a*=q
        for j in range(1,8):
            a[j]-=(t-q)*gamma*(L/2)*(-1)**j*comb(7,j)
        z[key]=a/(L*t/2)**np.r_[3,5:12]
    return z

def contact(x,k):
    n,r,up,L=box(k)
    i,j=np.triu_indices(n,1)
    gamma=np.where((i<up)==(j<up),1/3,1.)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    R=np.linalg.norm(v,axis=-1)
    z=np.maximum(1-2*R,0.)
    grad=gamma*L*(z**10-20*R*z**9)/np.maximum(R,1e-30)
    return (gamma*L*R*z**10).sum(1),aggregate(n,i,j,grad[:,:,None]*v)

def shift(x,k,beta=.5):
    src=anchor(k)
    t=dims(k)[1]/15.
    return tuple((t**beta-1)*(a+b)+(t-t**beta)*c
                 for a,b,c in zip(radial_j(x,src),planes(x,src),contact(x,src)))

def make():
    for key in new:
        n,r,up,L=box(key)
        p=Path('models',key,'params.npz')
        p.parent.mkdir(exist_ok=True,parents=True)
        np.savez(p,**transferred(key))
        Path('instances').mkdir(exist_ok=True)
        save('instances/'+key+'.json',dict(instance_id='HEG2D/square_'+key,model='HEG2D',
             lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))
        x=raw_data(anchor(key))['rows'][:4,0,2:2+2*n].copy().reshape(-1,n,2)
        for a,b,c,g,h in zip(radial_j(x,key),planes(x,key),shift(x,key),radial_j(x,anchor(key)),planes(x,anchor(key))):
            np.testing.assert_allclose(a+b-c,g+h,atol=1e-8,rtol=0)


if __name__=='__main__':make()
