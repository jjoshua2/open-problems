# SPDX-License-Identifier: Apache-2.0
"""Independent image sum, scalar derivatives and a signed projection control."""
from itertools import product
import json
from pathlib import Path
import numpy as np
from angular import Angular,A2,CAP


def reference(a,x):
    # Sum 9 images after reducing coordinates individually. No edge derivatives.
    p=(x @ a.inv) % 1.
    d=p[:,None,:]-p[None,:,:]
    vec=np.array([d+k for k in product((-1,0,1),repeat=2)])@a.cell
    v=(vec[...,0]+1j*vec[...,1])/np.sqrt(A2)
    u=abs(v)**2
    phase=np.exp(1j*np.angle(v))
    radial=u*u*np.maximum((4-u)/3,0)**3*np.exp(1-u)
    h=[np.ones(a.n)]
    for m in range(7):
        for k in range(3):
            f=(radial*(u-1)**k*phase**m).sum((0,1))
            h.append(f-(a.bg[k] if m==0 else 0.))
    z=np.stack(h)
    i,j,k=a.factors.T
    # Using the reversed displacement multiplies the three factors by
    # (-1)**(m+n+m+n), equal to one.
    return np.real((z[i]*z[j]*z[k].conj()).sum(1))


def check(a,b,tol=1.e-9):
    diff=float(np.max(abs(a-b)/(1+abs(b))))
    assert diff<tol, (diff,tol)
    return diff


def controls(n):
    a=Angular(n)
    rng=np.random.Generator(np.random.Philox(61000000+n))
    pos=np.array(list(product(range(-16,17),repeat=2)))
    sites=pos@np.array([[1.,0.],[.5,np.sqrt(.75)]])*np.sqrt(A2)
    # Integer site representatives in the same half-open cell.
    z=sites@a.inv+1.e-8
    sites=sites[((z>=0)&(z<1)).all(1)]
    assert len(sites)==n
    x=sites+rng.normal(size=(n,2))*.245
    w=rng.normal(0.,.0009,size=(2,len(a.labels)))
    report={}
    f=a(x[None])[0]
    report['reference']=check(f,reference(a,x))
    v=a(x[None],2)[0]
    report['values']=check(v[:,0],f)
    report['translationGradientSum']=check(v[:,2:].reshape(len(v),n,2).sum(1),np.zeros((len(v),2)))
    p=rng.permutation(n)
    Q=np.array([[.6,-.8],[-.8,-.6]])
    b=Angular(n)
    b.cell=a.cell@Q
    b.inv=np.ascontiguousarray(np.linalg.inv(b.cell))
    y=(x[p]+rng.normal(size=2)+rng.integers(-3,4,size=(n,2))@a.cell)@Q
    u=b(y[None],2)[0]
    report['invariant']=check(u[:,:2],v[:,:2],2.e-8)
    report['equivariant']=check(u[:,2:].reshape(len(v),n,2),v[:,2:].reshape(len(v),n,2)[:,p]@Q,2.e-8)
    # Partial coincidence and a cutoff edge. The added gradient is exchange equivariant.
    duplicate=x.copy()
    duplicate[0]=duplicate[1]
    duplicate[2]=duplicate[0]+[2*np.sqrt(A2),0.]
    h=a(duplicate[None],2)[0]
    report['contact']=check(h[:,2:4],h[:,4:6])
    report['contactReference']=check(h[:,0],reference(a,duplicate))
    report['crowded']=check(a(np.zeros_like(x)[None],2)[0,:,1:],np.zeros_like(v[:,1:]))
    report['weighted']=check(a(x[None],2,w)[0],w@v)
    dx=rng.normal(size=x.shape)
    dx/=np.linalg.norm(dx)
    step=2.e-5
    directional=(reference(a,x+step*dx)-reference(a,x-step*dx))/(2*step)
    report['directional']=check(directional,v[:,2:]@dx.ravel(),2.e-7)
    # All-coordinate five-point finite differences. Evaluate values only.
    offset=w@f-.08
    old,price=a.correction(x[None],w,offset,order=2)
    old,price=old[0],price[0]
    report['price']=check(price,(old[:,2:]**2).sum(1))
    expected=np.vstack([v,old])
    # Keep the original coarse stencil failure. The cutoff is C2. Small
    # steps improve the gradient near the cutoff but amplify trace roundoff.
    sweep={}
    for step in (.002,.001,.0005,.00025,.000125):
        corners=[]
        for d in (-2,-1,1,2):
            X=x+np.eye(2*n).reshape(-1,n,2)*(step*d)
            rhs=a(X)
            J=CAP*np.tanh((rhs@w.T-offset)/CAP)
            corners.append(np.c_[rhs,J])
        l,m,r,s=corners
        grad=(l-8*m+8*r-s).T/(12*step)
        trace=(-l+16*m-30*expected[:,0]+16*r-s).sum(0)/(12*step**2)
        g=check(grad,expected[:,2:],5.e-7 if step==.00025 else np.inf)
        t=check(trace,expected[:,1],3.e-5 if step==.001 else np.inf)
        sweep[str(step)]=dict(gradient=g,trace=t)
    report['sweep']=sweep
    report['allGradient']=sweep['0.00025']['gradient']
    report['allTrace']=sweep['0.001']['trace']
    return report


def signed():
    # Two pinned translates with opposite sign on part of the integration domain.
    x=2*np.pi*np.arange(8192)/8192
    p=np.stack([1+.5*np.cos(x),-.2+.7*np.sin(x)])
    d=np.stack([-.5*np.sin(x),.7*np.cos(x)])
    dd=np.stack([-.5*np.cos(x),-.7*np.sin(x)])
    j=.16*np.cos(2*x)
    jp=-.32*np.sin(2*x)
    jpp=-.64*np.cos(2*x)
    phi=p.sum(0)*np.exp(j)
    h=-np.exp(j)*(dd.sum(0)+2*jp*d.sum(0)+(jpp+jp*jp)*p.sum(0))
    target=phi@h/(phi@phi)
    lr=p[:,None]*p[None,:]*np.exp(2*j)
    local=-dd/p
    e=(local[:,None]+local[None,:])/2+jp*jp
    exact=np.average(e,weights=lr)
    check(exact,target,1.e-12)
    wrong=np.average(e,weights=abs(lr))
    assert abs(wrong-exact)>.01
    return dict(target=target,signed=exact,unsigned=wrong)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    result={n:controls(n) for n in (64,128)}
    result['toy']=signed()
    text=json.dumps(result,indent=1,allow_nan=False)
    print(text)
    Path('flex24/data/controls.json').write_text(text+'\n')
