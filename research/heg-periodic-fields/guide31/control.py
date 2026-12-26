"""Exact periodic quadrature, sign tests, and synthetic deletion controls."""
import numpy as np
from stats31 import write,ratio_rows,summarize,combine
from transfer import vectors


def quadrature():
    # Coordinates u,x for relative and center motion. H=-laplacian+V(u).
    # P projects x to its constant Fourier mode, so P psi = sin(u).
    u,x,h=[(2*np.pi*(np.arange(64)+a)/64).reshape(shape) for a,shape in
           [(.123,(-1,1,1)),(.277,(1,-1,1)),(.449,(1,1,-1))]]
    def eval_at(y):
        p=np.sin(u)+1.8*np.sin(2*u)*np.cos(y)
        t=(np.sin(u)+9*np.sin(2*u)*np.cos(y))/p
        du=(np.cos(u)+3.6*np.cos(2*u)*np.cos(y))/p
        dx=-1.8*np.sin(2*u)*np.sin(y)/p
        return p,t,du,dx
    m,tm,a,b=eval_at(x)
    l,tl,la,lb=eval_at(x-h/2)
    r,tr,ra,rb=eval_at(x+h/2)
    V=.8*np.cos(2*u)
    F=.37*np.cos(2*u)
    dF=-.74*np.sin(2*u)
    J=np.exp(2*F)
    def mean(w,v):
        return (w*v).sum()/w.sum()
    # Test sign-changing translated endpoints and both proposal normalizations.
    g=1+.55*np.cos(h)
    p=.65*g*m*m+.175*(l*l+r*r)
    w=l*r/p
    c=.17
    q=(.97*g+.03)*(.92*m*m+.04*(l*l+r*r))
    v=l*r/(c*q)
    assert np.min(w)<0 and np.max(w)>0 and abs(w).max()<=1/.35
    np.testing.assert_allclose([p.mean(),q.mean()],(m*m).mean(),atol=2e-13,rtol=0)
    z=p*w
    np.testing.assert_allclose(z,c*q*v,atol=2e-13,rtol=0)
    E=(tl+tr)/2+V
    T=(tl+tr)/2
    direct=(((np.cos(u)+np.sin(u)*dF)**2+V*np.sin(u)**2)*J).sum()/(J*np.sin(u)**2).sum()
    guide=m*m*(1+(a*a+b*b)/3)
    inv=1/(1+(a*a+b*b)/3)
    d1=m*m*J
    guided=mean(guide*inv*J,tm+V+dF**2)
    directPin=mean(d1,(a+dF)**2+b*b+V)
    tests=dict(signedNorm=z.mean()-.5,energy=mean(z,E)-.6,
               projectedResidual=mean(z,T-la*ra-lb*rb),
               guideResidual=mean(guide*inv,tm-a*a-b*b),
               guided=guided-directPin,shifted=mean(z*J,E+dF**2)-direct)
    assert max(abs(v) for v in tests.values())<2e-12,tests
    # Negative controls. Discard projection signs or omit the gradient cost.
    wrong=dict(unsigned=mean(abs(z)*J,E+dF**2)-direct,noCost=mean(z*J,E)-direct,
               noGuideWeight=mean(guide*J,tm+V+dF**2)-directPin)
    assert min(abs(v) for v in wrong.values())>1.e-3,wrong
    return dict(exact=direct,errors=tests,negativeControls=wrong)


def deleted():
    rng=np.random.default_rng(876221)
    w=rng.normal(.5,.8,(12,1024))
    e=rng.normal(size=w.shape)+.3*w
    f=.05*rng.normal(size=w.shape)
    a=w*np.exp(2*f)
    def calc(mask):
        return np.average(e[mask],weights=w[mask])-np.average((e+f*f)[mask],weights=a[mask])
    full=calc(slice(None))
    loo=[calc(np.arange(12)!=i) for i in range(12)]
    z=summarize(dict(A=ratio_rows(e,w),B=ratio_rows(e+f*f,a)),{'gain':{'A':1,'B':-1}})
    err=np.abs(np.array(z['stats']['gain']['value'])-[full,np.std(loo)*np.sqrt(11)])
    assert err.max()<1.e-12
    # Historical U and V lengths have different supported block sizes.
    jobs=[]
    for width in (4096,3072):
        z0=rng.standard_normal((12,width))
        jobs.append((.5,summarize({"E":ratio_rows(z0,np.ones_like(z0))})["stats"]["E"]))
    combo=combine(jobs)
    assert combo==combine(jobs[::-1])
    assert "2048" not in combo["blocks"] and "1024" in combo["blocks"]
    # Fail closed on a single chain carrying more than the total signed mass.
    w[:]=-1
    w[0]=14
    try:
        summarize({'invalid':ratio_rows(e,w)})
    except AssertionError:
        return dict(errors=err,invalidRejected=True)
    raise AssertionError('bad chain accepted')


if __name__=='__main__':
    for p in 'GC':
        for n in (64,128):
            for r in range(30,34):
                vectors(p,n,r)
    a=dict(quadrature=quadrature(),deletion=deleted())
    print(a)
    write('controls',a)
