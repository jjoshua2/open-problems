"""Ring theory with no fitted number against the trained numbers of a 3D state: u, y, s, t for every star of G.
N T(d,d') = u + y (x+x') - s (x^2+x'^2) + t x x',  x = k.g = (d - q^2/2)/q,  x' = -l.g.  The contact terms of the state are added to its u.
usage: coef.py N_up rs params.txt"""
import sys, numpy as np
from lifts2 import *
from collections import defaultdict
def contact(q, L, F=.4):
    """Fourier transform of -c F exp(-r/F) (1-(r/R)^2)^3, R = L/2, for unit cusp c = 1"""
    r, w = np.polynomial.legendre.leggauss(200); R = L/2; r = (r+1)/2*R; w = w/2*R
    return (4*np.pi*r*np.sin(q*r)/q * (-F*np.exp(-r/F)*(1-(r/R)**2)**3) * w).sum()
def theory(n1, rs, q2max, terms=[(0,0),(0,1),(1,1),(0,2)]):
    N = 2*n1; ch, L = channels(N, 3, q2max); out = {}
    for q, qv, d in ch:
        u, c = np.unique(d, return_counts=True); g = 2.0*c; v = 4*np.pi/q/q/L**3*rs
        P, E, E0 = best(u, g, v, terms); x = (u-q*q/2)/q; i, j = np.triu_indices(len(u))
        A = np.array([np.ones(len(i)), x[i]+x[j], -(x[i]**2+x[j]**2), x[i]*x[j]]).T; co = np.linalg.lstsq(A, N*P[i, j], rcond=1e-9)[0]; out[qv] = (q, len(u), co)
    return out, L
if __name__ == '__main__':
    n1 = int(sys.argv[1]); rs = float(sys.argv[2]); N = 2*n1; out, L = theory(n1, rs, 24); p = defaultdict(float)
    for l in open(sys.argv[3]):
        w = l.split()
        if l[0] != '#' and w[0] in 'UYST': p[w[0], int(w[1]), int(w[2])] = float(w[3])
    st = sorted(out, key=lambda a: (sum(b*b for b in a), sorted(a, reverse=True)))
    print('star  q    x |  u theory  like  unlike |  y theory like unlike |  s theory like unlike | t theory like unlike')
    for s, a in enumerate(st):
        q, m, (u, y, S, t) = out[a]; ct = contact(q, L)*N/L**3*rs
        print('%s %.2f %d | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f | %7.3f %7.3f %7.3f' % (''.join(map(str, a[::-1])), q, m, u, p['U',0,s]+.25*ct, p['U',1,s]+.5*ct, y, p['Y',0,s], p['Y',1,s], S, p['S',0,s], p['S',1,s], t, p['T',0,s], p['T',1,s]))
