"""Every directed hop of two small rings, with deliberately vanishing projected sums."""
import numpy as np
from direct_exact import test
from envelope import Point,rules,estimator,coefficients
from step_curve import KNOTS
from joint import REF

def check(L,n):
    H,C,_=test(L,n,np.ones(L))
    # Arbitrary columns are sufficient for the estimator identity. Create exact zeros.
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
    worst=0;dropped=0;checks=0
    for ly,w in [(16,np.ones(L)),(32,np.sqrt([1,2,1]))]:
        x=Point(o[i,None],w);y=Point(o[j,None],w)
        assert (abs(x.A)<1.e-14).any()
        if ly==16:assert (x.A==0).any()
        def group(a):return w*np.stack([np.roll(a,-k,axis=-1) for k in range(len(w))],-1)
        a=group(C);A=a.sum(-1);u=group(Hc)-REF[ly]*a
        def response(scale,d):
            v=np.divide(d,scale,out=np.zeros_like(d),where=scale>0)
            return -scale*np.sign(v)*np.interp(abs(v)*np.sqrt(96*6*ly),KNOTS,np.r_[0,b.cumsum()])
        for rule in rules:
            s=abs(a).sum(-1)
            if rule=='before':psi=A+response(abs(a),u).sum(-1)
            else:
                scale={'mixed':abs(A),'half':(abs(A)+s)/2,'absolute':s,
                       'norm':np.sqrt((a*a).sum(-1)),'rms':np.sqrt((a*a).mean(-1))}[rule]
                psi=A+response(scale,u.sum(-1))
            exact=(psi*(H@psi)).sum()/(psi**2).sum()/L
            for lam in (.1,.5,1.):
                z=estimator(x,y,r,m,L,x.response(rule,ly,b),y.response(rule,ly,b),lam)
                num,den,_,edge=mass@z[:,0]
                worst=max(worst,abs(num/den-exact))
                dropped=max(dropped,abs((num-edge)/den-exact))
                checks+=1
    print('ring',L,'directed hops',len(i),'checks',checks,'max error',worst,
          'max error dropping bond term',dropped)
    assert worst<1.e-12 and dropped>1.e-5

if __name__=='__main__':
    check(4,2)
    check(8,1)
