# exact energy through second order in rs for the closed-shell 2D gas in a square cell (hartree per electron)
import numpy as np, sys
def second(n,M):
    """E2 total: independent of rs. Momentum integers; L=rs sqrt(pi n); v(q)=2pi/(L^2 |q|)=L/(L^2|m|); energies (2pi/L)^2 m^2/2."""
    nu=n//2; g=np.arange(-M,M+1); a,b=np.meshgrid(g,g,indexing='ij'); m=np.stack([a.ravel(),b.ravel()],1); e=(m**2).sum(1); o=np.lexsort((m[:,1],m[:,0],e)); occ=m[o][:nu]; eF=(occ**2).sum(1).max()
    q=m[e>0]; q=q[(q**2).sum(1)<=M*M]; vq=1/np.sqrt((q**2).sum(1)); D=0.; X=0.
    for k in occ:
        ka=k+q; ea=(ka**2).sum(1); ok=ea>eF; Q=q[ok]; va=vq[ok]; A=ka[ok]; EA=ea[ok]
        for p in occ:
            B=p-Q; EB=(B**2).sum(1); s=EB>eF; den=(EA+EB-(k**2).sum()-(p**2).sum())[s]; v=va[s]; x=((A[s]-p)**2).sum(1)   # exchange momentum a - p
            D+=(v*v/den).sum(); X+=(v/np.sqrt(np.where(x>0,x,np.inf))/den).sum()
    # total = -(1/2) sum_{ij ab} over spins: direct x 4 spin pairs, exchange x 2 ; |v|^2 = 1/L^2/m^2, denominator (2pi/L)^2/2 * den
    pre=1/(2*np.pi**2); return -pre*(2*D-X)/1/n
def hf(n,rs):
    nu=n//2; g=np.arange(-9,10); a,b=np.meshgrid(g,g); m=np.stack([a.ravel(),b.ravel()],1); e=(m**2).sum(1); occ=m[np.lexsort((m[:,1],m[:,0],e))][:nu]; L=rs*np.sqrt(np.pi*n)
    T=2*(occ**2).sum()*(2*np.pi/L)**2/2; d=((occ[:,None]-occ[None])**2).sum(-1); X=-(1/np.sqrt(d[d>0])).sum()/L
    # Madelung constant of the square cell, neutral background: xi = -3.900265/L
    return (T+X)/n-3.900264920001956/L/2
if __name__=='__main__':
    for n in (18,26,42):
        r=[(M,second(n,M)) for M in (12,18,26,36)]; Ms=np.array([x[0] for x in r],float); E=np.array([x[1] for x in r]); 
        c=np.polyfit(1/Ms[1:]**2,E[1:],2)[-1]; print(n,E.round(6),'extrapolated',round(c,6),{rs:round(hf(n,rs),6) for rs in (.1,.5,1,2)},flush=True)
