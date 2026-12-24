"""Bounded three-electron crowding term adapted to fcc102 (Muse).
w_i = sum_k alpha_k Phi_k(i), logpsi += sum_i 0.5*tanh(w_i/0.5)
Phi_{ell,s}(i) = ((sum_{j in s,j!=i} g_ell(r_ij))^2 - sum g_ell^2)/10
g_ell(r)=exp(-(r/ell)^2)*(1-(r/LC)^2)^3 for r<LC else 0, ell in 1,2,4 bohr,
s in same/opposite spin relative to i. 6 alphas, start 0.
"""
import numpy as np
ELLS=np.array([1.0,2.0,4.0]); LC=6.514446; SCALE=10.0; N=102; NUP=51

def features(d, dist):
    """d (B,N,N,3) MIC displacements, dist (B,N,N). Returns Phi (B,N,6)."""
    B=len(dist); spin=np.array([0]*NUP+[1]*(N-NUP))
    same=(spin[:,None]==spin[None,:]); off=~np.eye(N,dtype=bool)
    phis=[]
    for ell in ELLS:
        g=np.where(dist<LC, np.exp(-(dist/ell)**2)*(1-(dist/LC)**2)**3, 0.0)
        g=np.where(off[None],g,0.0)
        for mask in (same,~same):
            gm=np.where(mask[None],g,0.0)
            c=gm.sum(2); phis.append((c*c-np.sum(gm*gm,2))/SCALE)
    return np.stack(phis,axis=2)  # (B,N,6) ell-major, same/opp

def logabs(alpha, d, dist):
    phi=features(d,dist); w=phi@alpha
    return np.sum(0.5*np.tanh(w/0.5),axis=1), phi, w

def ok(alpha, phi, w):
    """d logpsi/d alpha (B,6)"""
    sech2=1.0/np.cosh(w/0.5)**2
    return np.einsum('bi,bik->bk',sech2,phi)
