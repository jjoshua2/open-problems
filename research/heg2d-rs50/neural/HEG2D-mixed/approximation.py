# SPDX-License-Identifier: Apache-2.0
"""Test a one-dimensional variational inverse and response curvature on existing draws."""
from data import *
from response import reference,moments
from build_neural import reduce


def rayleigh(R):
    # v=(I/2+4H)D, C=I+16H^2. Maximize 2v'w-w'Cw over w=t v.
    # A = -k v'v, B = -k v'Cv. Envelope derivative uses 2t dA - t^2 dB.
    l,e,f,m,K=R
    a=np.array([0,.25,4,16,0,0,0,0])
    b=a+16*np.roll(a,2)
    num,den=f@a,f@b
    t=np.divide(num,den,out=np.zeros_like(num),where=den!=0)
    assert np.all((t>=0)&(t<=1+1e-9))
    d=2*t[:,:,None]*a-t[:,:,None]**2*b
    d[:,:,0]=5/3
    exact=evaluate(R,np.eye(8)[ids].T@spectral)
    y=l+2*(d*f).sum(-1)
    v=e+(d*m).sum(-1)+np.einsum('ijk,ijkl,ijl->ij',d,K,d)
    gap=.5*(y-exact[:,:,0])
    assert gap.min()>-1e-9
    u=stats(np.stack([y,v],-1))
    return dict(gap_mean=gap.mean(),gap_sd=gap.std(),saving=gain(u,stats(exact)),ess=u[3],peak=u[5])


def restrict(a):
    d,U=np.linalg.eigh(matrix(a))
    B=d[-1]*np.outer(U[:,-1],U[:,-1])
    return np.array([a[0],B[1,1],B[0,0]-B[1,1],8*B[0,1]])


def curvature(R):
    p=select(R,slice(len(R[0])//2))
    v=select(R,slice(len(R[0])//2,None))
    a=solve(p)
    y=evaluate(p,reference)
    g,B,_=moments(p)
    w=weights(y[:,:,0])
    f,m,K=p[2:]
    def avg(x):return np.einsum('ij,ij...->...',w,x)
    F=f-avg(f)
    T=m+2*K@reference
    X=np.einsum('ij,ija,ijb->ab',w,F,T)
    H=2*B+2*(X+X.T)+4*np.einsum('ij,ija,ijb->ab',w*(y[:,:,1]-avg(y[:,:,1])),F,F)
    d=a-reference
    def value(t):return stats(evaluate(p,reference+t*d))[0]
    h=.002
    fd=(value(h)+value(-h)-2*value(0))/h**2
    # central finite differences include O(h^2) error
    np.testing.assert_allclose(fd,d@H@d,rtol=.001,atol=.002)
    model=stats(evaluate(v,a))
    states={'rank1':restrict(a),'zero':np.zeros(4),'pair':solve(p,True),'full':a}
    return dict(coef=a,eigenvalues=np.linalg.eigvalsh(matrix(a)),free_eigenvalues=np.linalg.eigvalsh(
                matrix(reference-.5*np.linalg.solve(B+.01*np.diag(B.diagonal()),g))),
                kinetic=2*d@B@d,exact=d@H@d,finite=fd,exact_min=np.linalg.eigvalsh(H).min(),
                arms={j:dict(loss=gain(model,t),ess=t[3],peak=t[5]) for j,c in states.items()
                      for t in [stats(evaluate(v,c))]})


if __name__=='__main__':
    ray={}
    cur={}
    for k in old[0]:
        cur[k]=curvature(archived(k)[1][-1])
        if dims(k)[1]==5:continue
        source=next(Path(p,'archive',k+'.npz') for p in ['../HEG2D-repair','../HEG2D-hierarchy'] if Path(p,'archive',k+'.npz').exists())
        ray[k]=rayleigh(unpack(np.load(source)['z'][:,:,1]))
        print(k,np.round(ray[k]['saving'],3))
    for rs in (30,40,50):
        a=np.load(src/f'archive/n{rs}.npz')['a']
        z=np.load(src/f'archive/n{rs}_1.npz')['z']
        for s in np.arange(5)/4:
            cur[f'n{rs}_{s}']=curvature(reduce(z,a,s-.5))
    for k,v in cur.items():
        print(k, np.round([v['kinetic'],v['exact'],v['exact_min']],3),
              np.round(v['free_eigenvalues'],2),np.round(v['arms']['rank1']['loss'],3))
    save('rayleigh.json',ray)
    save('curvature.json',cur)
