"""3D Ewald Coulomb energy (Hartree) for N electrons in a cubic box, bohr input, rs-unit internal (as gas.cpp)."""
import numpy as np
from scipy.special import erfc
N=14; RS=30.
L=(N*4*np.pi/3)**(1/3.)   # rs units
ALPHA=3.2/L
def _waves():
    k=2*np.pi/L; out=[]
    for a in range(0,7):
        for b in range(-6,7):
            for c in range(-6,7):
                m=a*a+b*b+c*c
                if ((not a) and (b<0 or (not b and c<=0))) or m>36: continue
                q=k*np.sqrt(m); z=q/(2*ALPHA)
                out.append(((a,b,c),m,(k*a,k*b,k*c),4*np.pi*np.exp(-z*z)/(q*q)/L**3))
    out.sort(key=lambda w:w[1]); return out
W=_waves()
KV=np.array([w[2] for w in W]); WV=np.array([w[3] for w in W])
BG=-N*ALPHA/np.sqrt(np.pi)-N*N*(np.pi/(2*ALPHA*ALPHA))/L**3
IMG=np.array([(a,b,c) for a in range(-2,3) for b in range(-2,3) for c in range(-2,3)],float)*L
def potential_rs(y):
    """y: (N,3) in rs units. Returns Hartree * rs (i.e. energy in units of 1/rs Hartree)."""
    y=np.asarray(y).reshape(N,3)
    v=BG
    for i in range(N):
        for j in range(i+1):
            d=y[i]-y[j]; d=d-L*np.rint(d/L)
            q=((d+IMG)**2).sum(1)
            ok=(q>0)&(q< (1.9*L)**2)
            t=np.sqrt(q[ok])
            v+=(0.5 if i==j else 1.0)*np.sum(erfc(ALPHA*t)/t)
    ph=y@KV.T
    rho_c=np.cos(ph).sum(0); rho_s=np.sin(ph).sum(0)
    v+=np.sum(WV*(rho_c**2+rho_s**2))-N*WV.sum()  # self term: each |Z_i|^2 = 1
    return v
def potential_hartree(x_bohr):
    return potential_rs(np.asarray(x_bohr).reshape(N,3)/RS)/RS
