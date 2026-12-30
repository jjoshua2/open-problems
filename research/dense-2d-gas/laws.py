"""Pair laws of a refitted state: total pair function per shell, turned into Gaskell's form.
W(q) = -2 rho u(q); the random-phase optimum is W = -1/S0 + sqrt(1/S0^2 + (1-G) 8 rs/kappa^3), kappa = q rs.
Inverting gives 1-G for the charge channel, and the same form with 0 in place of 1 for the spin channel."""
import sys, numpy as np, eg, dense
from scipy.special import j0
def s0(n,M):
    nu=n//2; g=np.arange(-9,10); a,b=np.meshgrid(g,g); m=np.stack([a.ravel(),b.ravel()],1); occ=m[np.lexsort((m[:,1],m[:,0],(m**2).sum(1)))][:nu]; S=set(map(tuple,occ))
    return np.array([1-sum((k[0]+q[0],k[1]+q[1]) in S for k in occ)/nu for q in M])
def shells(kmax):
    r=[]
    for a in range(0,kmax+1):
        for b in range(0,a+1):
            if 0<a*a+b*b<=kmax*kmax: r.append((a,b))
    r.sort(key=lambda t:t[0]**2+t[1]**2); return np.array(r)
def pairq(g,s,M):
    """Fourier transform (same, opposite) of the pair function on modes M, including cusp part"""
    c=s['c']; Lc=g.Lc; r=(np.arange(4000)+.5)/4000*Lc; x=r/Lc; q=2*np.pi/g.L*np.sqrt((M**2).sum(1)); out=[]
    J=j0(np.outer(q,r)); w=2*np.pi*r*Lc/4000
    for k,ga in ((0,1/3),(1,1.)):
        a=c[1+8*k:9+8*k]; f=a[0]*(1+3*x)-ga*Lc*x+sum(a[l]*x**(l+1) for l in range(1,8)); u=(x-1)**3*f; out.append(J@(w*u))
    e=(M**2).sum(1); low=np.unique((lambda t:t[t>0])(np.array([a*a+b*b for a in range(9) for b in range(9)])))[:8]
    for i in range(len(M)):
        k=np.searchsorted(low,e[i])
        if k<8 and low[k]==e[i]: p,ps=c[17+k],c[25+k]; out[0][i]+=g.L**2*(p+ps); out[1][i]+=g.L**2*(p-ps)
    return q,out[0],out[1]
def law(g,s,kmax=8):
    M=shells(kmax); q,us,uo=pairq(g,s,M); rho=g.n/g.L**2; S=s0(g.n,M); k=q*g.rs; r=[]
    for u in ((us+uo)/2,(us-uo)/2): W=-2*rho*u; r+=[W,((W+1/S)**2-1/S**2)*k**3/(8*g.rs)]
    return k,S,*r
if __name__=='__main__':
    np.set_printoptions(precision=3,suppress=True,linewidth=200)
    for a in sys.argv[1:]:
        cell,f=a.split('='); g=dense.gas(cell); s=dict(np.load(f)); k,S,Wc,Gc,Ws,Gs=law(g,s); print(cell); print(' kappa',k[:14]); print(' W/rs',(Wc/g.rs)[:14]); print(' 1-G+',Gc[:14]); print(' -G- ',Gs[:14])
