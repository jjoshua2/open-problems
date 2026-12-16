# SPDX-License-Identifier: Apache-2.0
"""Minimal integrated positive radial slope in a polynomial square family."""
from carrier import *
from numpy.polynomial import Polynomial as Poly
from fractions import Fraction

# P4^(2,2)(1-2x) / P4^(2,2)(1) via terminating hypergeometric series.
def polynomial():
    p=Poly([Fraction(1),Fraction(-12),Fraction(45),Fraction(-66),Fraction(33)])
    z=Poly([Fraction(1),Fraction(-1)])
    # The hypergeometric coefficients are (-4)_j (9)_j / ((3)_j j!).
    g=z*z*p*p
    for j in range(1,5):
        assert sum(c/(j+i+2) for i,c in enumerate((p*z*z).coef))==0
    a=Poly([Fraction(0)]+[c/(i+1) for i,c in enumerate(g.coef)])
    height=sum(a.coef)
    assert height==Fraction(1,30)
    h=a-height
    b,rem=divmod(h,-z*z*z)
    assert (rem.coef==0).all()
    return Poly(np.asarray(b.coef,float)),Poly(np.asarray(g.coef,float)),float(height)

poly,der,height=polynomial()
def compact(x,k):
    n,r,up,L=box(k)
    i,j=np.triu_indices(n,1)
    gamma=np.where((i<up)==(j<up),1/3,1.)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    R=np.linalg.norm(v,axis=-1)
    a=np.minimum(2*R,1)
    grad=gamma*L*der(a)/np.maximum(R,1e-30)
    return (gamma*L/2*poly(a)*(a-1)**3).sum(1),aggregate(n,i,j,grad[:,:,None]*v)

def build_model(k):
    n,r,up,L=box(anchor(k))
    t=dims(k)[1]/r
    q=np.sqrt(t)
    z=transferred(k)
    for spin,gamma in [('par',1/3),('anti',1.)]:
        key='u_'+spin
        j=np.r_[0,2:9]
        c=gamma*(L/2)*poly.coef[j]
        z[key]=(q*params(anchor(k))[key]*(L/2)**(j+3)+(t-q)*c)/(L*t/2)**(j+3)
    return z

def delta(x,k,source=None,variant=compact):
    src=anchor(k)
    t=dims(k)[1]/15.
    q=np.sqrt(t)
    if source is None:source=src
    return tuple(q*(a+b)+(t-q)*c-d-e for a,b,c,d,e in zip(
        radial_j(x,src),planes(x,src),variant(x,src),radial_j(x,source),planes(x,source)))

far=['21_P_21_0_35','26_P_13_13_35']
near=[k[:-2]+'23' for k in far]
test=near+far

def make_compact():
    for key in test:
        n,r,up,L=box(key)
        p=Path('models',key,'params.npz')
        p.parent.mkdir(exist_ok=True,parents=True)
        np.savez(p,**build_model(key))
        save('instances/'+key+'.json',dict(instance_id='HEG2D/square_'+key,model='HEG2D',
             lattice='square',boundary='P',n_sites=n,params=dict(rs=r,N_up=up,N_dn=n-up,twist='Gamma')))
        x=raw_data(anchor(key))['rows'][:8,0,2:2+2*n].copy().reshape(-1,n,2)
        for change0 in delta(x,key,key):np.testing.assert_allclose(change0,0,atol=1e-7,rtol=0)

if __name__=='__main__':
    print(poly,der,height)
    make_compact()
