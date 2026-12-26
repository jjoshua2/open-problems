"""Test the state, directed-hop cost and energy formulas by full enumeration."""
import numpy as np
from direct_exact import test
from envelope import Point,estimator,coefficients
from sparse_step import mask,rates
from step_curve import KNOTS
from joint import REF

def check(L,n):
    H,C,_=test(L,n,np.ones(L))
    C[0]=(-1.)**np.arange(L)
    C[1,:3]=[np.sqrt(2),-2,np.sqrt(2)]
    rho=(C*C).sum(-1)+C.sum(-1)**2/3.
    Hc=H@C/L
    o=np.stack([np.log(abs(C)),np.sign(C),Hc/C],-1)
    i,j=np.nonzero(H-np.diag(H.diagonal()))
    deg=np.bincount(i);r=np.arange(len(i))[:,None]
    m=np.stack([deg[i],-H[i,j]],-1)[:,None]
    mass=rho[i]/rho.sum()/deg[i]
    b=coefficients()
    worst=np.zeros(3);checks=0
    for ly,w in [(16,np.ones(L)),(32,np.sqrt([1,2,1]))]:
        x=Point(o[i,None],w);y=Point(o[j,None],w)
        def group(a):return w*np.stack([np.roll(a,-k,axis=-1) for k in range(len(w))],-1)
        a=group(C);A=a.sum(-1);u=group(Hc)-REF[ly]*a
        T=abs(a).sum(-1);s=(abs(A)+T)/2
        v=u.sum(-1)/s
        d=-s*np.sign(v)*np.interp(abs(v)*np.sqrt(96*6*ly),KNOTS,np.r_[0,b.cumsum()])
        for p in [1/6,1/3,.5,2/3]:
            t=abs(A)<p*T
            psi=A+t*d
            exact=[(psi*(H@psi)).sum()/(psi**2).sum()/L,
                   ((psi**2)*t).sum()/(psi**2).sum(),
                   ((psi[i]**2)*t[j]).sum()/(psi[i]**2).sum()]
            tx=mask(x,p);ty=mask(y,p)
            D=tx*x.response('half',ly,b);F=ty*y.response('half',ly,b)
            def ratio(z):
                num,den=mass@z[:,0,:2]
                return num/den
            z=estimator(x,y,r,m,L,D,F,.5)
            calc=[ratio(u) for u in (z,*rates(x,D,tx,ty,r,m))]
            worst=np.maximum(worst,abs(np.subtract(exact,calc)))
            checks+=3
    print('ring',L,'directed hops',len(i),'checks',checks,'max errors energy, state, neighbor',worst)
    assert worst.max()<1.e-12
if __name__=='__main__':
    check(4,2)
    check(8,1)
