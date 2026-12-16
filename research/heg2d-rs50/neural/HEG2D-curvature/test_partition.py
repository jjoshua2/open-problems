# SPDX-License-Identifier: Apache-2.0
"""Check the split using a literal expansion over four particle labels."""
import numpy as np
from extract import fields,par,terms

def check():
    n=8
    scale=n/26
    x=np.random.default_rng(61).random((n,2))
    d=np.zeros((n,n,2))
    h=np.zeros((n,n,2,2))
    beta=np.array([.65,1.,1.6,2.5,4.,6.5])*4*np.pi**2*scale
    for i in range(n):
        for j in range(n):
            if i==j:continue
            z=x[i]-x[j]
            z-=np.rint(z)
            for a in range(-2,3):
                for b in range(-2,3):
                    r=z+[a,b]
                    alpha=beta*(r@r)
                    u=-np.pi/156*par*np.exp(-alpha)*(alpha<=45)
                    d[i,j]+=u.sum()*r
                    h[i,j]+=u.sum()*np.eye(2)-2*(beta@u)*np.outer(r,r)
    q=np.zeros(5)
    c=np.zeros(5)
    for i in range(n):
        for j in range(n):
            for k in range(n):
                q[len({i,j,k})]+=d[i,j]@d[i,k]
                for l in range(n):
                    c[len({i,j,k,l})]+=(d[i,k]@h[i,j]@(d[i,l]-d[j,l]))
    rs=50
    L=rs*np.sqrt(np.pi*n)
    V,_=terms(x[None],4,rs,L,1.,True)
    Q,A,C2,C3,C=V[0,[1,2,3,4,6]]/(-5382.305237705831*scale)
    np.testing.assert_allclose([A,Q-A],q[2:4],atol=1.e-14,rtol=0)
    np.testing.assert_allclose([C2,C3,C-C2-C3],c[2:],atol=1.e-14,rtol=0)
    print('Distinct-label sums agree.')
if __name__=='__main__':check()
