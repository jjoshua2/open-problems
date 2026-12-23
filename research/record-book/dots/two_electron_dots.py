"""Two electrons in a 2D harmonic dot: exact ground-state energy, two independent ways.
H = sum(-1/2 lap + 1/2 w^2 r^2) + 1/r12.  E = w + eps, with [-lap_r + w^2 r^2/4 + 1/r] phi = eps phi (relative motion, m=0)."""
import mpmath as mp, numpy as np, sys
def series_root(w,eps0,dps=50,R=None):
    mp.mp.dps=dps; w=mp.mpf(w)
    R=R or mp.sqrt(4*mp.mpf(dps)*mp.log(10)/w/1.3)     # e^{-w r^2/4} tiny
    def phi(eps):
        a=[mp.mpf(1),mp.mpf(1)]; s=a[0]+a[1]*R; p=R; k=0
        while True:
            t=(a[k+1]-eps*a[k]+(w*w/4*a[k-2] if k>=2 else 0))/mp.mpf((k+2)**2)
            a.append(t); p*=R; term=t*p; s+=term; k+=1
            if k>50 and abs(term)<mp.mpf(10)**(-dps)*max(1,abs(s)) and abs(a[k]*p/R)<mp.mpf(10)**(-dps)*max(1,abs(s)): break
            if k>20000: raise RuntimeError
        return s
    return mp.findroot(phi,(eps0*(1-1e-9),eps0*(1+1e-9)),solver='secant',tol=mp.mpf(10)**(-dps//2),verify=False)
def dvr(w,n=400,scale=None):
    """Independent check: finite-difference-free solution in a Laguerre basis (r^k e^{-a r}) by Gauss quadrature, double precision."""
    from numpy.polynomial.legendre import leggauss
    # B-spline-free: use Legendre spectral elements on [0,Rmax]
    Rm=np.sqrt(4*40/w); ne=40; p=12
    x,wt=leggauss(p+4)
    from numpy.polynomial import legendre as L
    # nodal basis at GLL points
    from numpy.polynomial.legendre import Legendre
    dP=Legendre.basis(p).deriv(); gll=np.concatenate([[-1],np.sort(dP.roots().real),[1]])
    V=np.vander(gll,p+1,increasing=True); C=np.linalg.inv(V)
    B=np.vander(x,p+1,increasing=True)@C
    dV=np.zeros((len(x),p+1)); 
    for k in range(1,p+1): dV[:,k]=k*x**(k-1)
    D=dV@C
    ed=np.linspace(0,1,ne+1)**1.5*Rm; n=ne*p+1; H=np.zeros((n,n)); S=np.zeros((n,n))
    for e in range(ne):
        h=(ed[e+1]-ed[e])/2; r=ed[e]+h*(x+1); W=wt*h; idx=slice(e*p,e*p+p+1)
        H[idx,idx]+=(D.T*(W*r/h/h))@D+(B.T*(W*(w*w*r**3/4+1)))@B
        S[idx,idx]+=(B.T*(W*r))@B
    H=H[:-1,:-1]; S=S[:-1,:-1]
    import scipy.linalg as sl
    return sl.eigh(H,S,eigvals_only=True,subset_by_index=[0,0])[0]
if __name__=='__main__':
    for name,w in [('1',mp.mpf(1)),('1/6',mp.mpf(1)/6),('0.5',mp.mpf('0.5')),('0.28',mp.mpf('0.28')),('0.25',mp.mpf('0.25')),('0.1',mp.mpf('0.1')),('1/36',mp.mpf(1)/36),('1/64',mp.mpf(1)/64),('0.01',mp.mpf('0.01'))]:
        e0=dvr(float(w)); 
        e=series_root(w,mp.mpf(e0),dps=60)
        print(name,'  series',mp.nstr(e+w,18),'  elements %.12f'%(e0+float(w)), flush=True)
