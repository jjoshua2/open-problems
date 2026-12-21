"""Direct Ewald Hessian on periodic, unstrained BCC supercells in rs coordinates."""
import json, numpy as np
from scipy.special import erfc
from pathlib import Path
from itertools import product
def lattice(m):
    a=(8*np.pi/3)**(1/3)
    lat=np.array(list(product(range(m),repeat=3)))
    return a*np.vstack([lat,lat+.5]),m*a
def kernels(x,L,b):
    # Compute only the block row originating at one lattice site.
    n=len(x);V=L**3;alpha=b/L;c=2*alpha/np.sqrt(np.pi)
    p=x-L*np.rint(x/L)
    cutoff=8/alpha;d=int(np.ceil(cutoff/L+.5))
    real=np.zeros(n);dr=np.zeros((n,3,3))
    for shift in product(range(-d,d+1),repeat=3):
        y=p+np.array(shift)*L;r=np.linalg.norm(y,axis=1)
        q=(r>0)&(r<cutoff)
        if not q.any():continue
        e=y[q]/r[q,None];r=r[q]
        v=erfc(alpha*r)/r
        g=c*np.exp(-(alpha*r)**2)
        a=-(v+g)/r**2
        h=2*alpha**2*g-3*a
        real[q]+=v
        dr[q]+=a[:,None,None]*np.eye(3)+h[:,None,None]*e[:,:,None]*e[:,None,:]
    mmax=int(np.ceil(8*b/np.pi))
    g=np.array(list(product(range(-mmax,mmax+1),repeat=3)))*2*np.pi/L
    r=np.linalg.norm(g,axis=1)
    g=g[(r>0)&(r<16*alpha)]
    q=(g*g).sum(1)
    w=4*np.pi*np.exp(-q/(4*alpha**2))/(V*q)
    Y=np.cos(p@g.T)*w
    h=dr-(Y@(g[:,:,None]*g[:,None,:]).reshape(-1,9)).reshape(n,3,3)
    e=.5*(real.sum()+Y.sum()-c-n*np.pi/(V*alpha**2))
    return e,h
def run(m):
    x,L=lattice(m);n=len(x)
    e,h=kernels(x,L,3.2);e2,h2=kernels(x,L,4.1)
    convergence=max(abs(e-e2),abs(h[1:]-h2[1:]).max())
    assert convergence<2.e-11
    tr=abs(np.trace(h[1:],axis1=1,axis2=2)-3/n).max()
    assert tr<1.e-11
    key=np.rint(x*2*m/L).astype(int)
    idx={tuple(a):i for i,a in enumerate(key)}
    ids=np.array([[idx[tuple(y)] for y in (key-a)%(2*m)] for a in key])
    h[0]=0.;H=-h[ids];H[np.arange(n),np.arange(n)]=h.sum(0)
    spec=np.linalg.eigvalsh(H.transpose(0,2,1,3).reshape(3*n,3*n))
    assert abs(spec[:3]).max()<1.e-11 and spec[3]>0
    z=np.sqrt(spec[3:]).sum()/(2*n)
    # Characters of the BCC translation group modulo the periodic box.
    grid=np.array(list(product(range(m),repeat=3)))
    freq=np.vstack([grid,grid+[m,0,0]])*(2*np.pi/L)
    D=H[0,0][None]-(np.cos(freq@x.T)@h.reshape(n,9)).reshape(-1,3,3)
    ev=np.linalg.eigvalsh(D)
    kohn=max(abs(ev[1:].sum(1)-3))
    assert kohn<1.e-10 and np.max(abs(np.sort(ev.ravel())-spec))<1.e-10
    R=np.mgrid[-m:m+1,-m:m+1,-m:m+1].reshape(3,-1).T
    s=np.sort((R*R).sum(1))
    return dict(m=m,n=n,closed=bool(s[n//2-1]<s[n//2]),half=L/2,mad=e,zpe=z,
                minNonzero=spec[3],traceError=tr,kohn=kohn,alphaError=convergence,
                corrected=z+np.sqrt(3)/(2*n),energy={str(r):1.e6*(e/r+z/r**1.5) for r in (30,60,90)})
if __name__=='__main__':
    lst=[run(m) for m in range(1,7)]
    for row in lst:print(row['n'],row['closed'],row['mad'],row['zpe'],row['corrected'],row['energy']['90'])
    Path('stiffness/data/bcc.json').write_text(json.dumps(lst,indent=1))
