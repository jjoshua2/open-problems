"""Writes the state whose numbers all come from ring theory (nothing fitted). usage: nofit.py N_up rs out.txt [like-spin factor on/off]"""
import sys, numpy as np
from coef import theory, contact
def write(n1, rs, out, damp=False, q2max=24, q2tensor=6):
    N = 2*n1; th, L = theory(n1, rs, q2max); st = sorted(th, key=lambda a: (sum(b*b for b in a), sorted(a, reverse=True)))
    with open(out, 'w') as f:
        f.write('# %d %d %g ring theory, no fitted number\n' % (n1, n1, rs))
        for s, a in enumerate(st):
            q, m, (u, y, S, t) = th[a]; q2 = sum(b*b for b in a); ct = contact(q, L)*N/L**3*rs
            if q2 > q2tensor: # no tensors there: put their part into the backflow (nearest straight line)
                x = np.array([0., 2*np.pi/L]); y = y - S*x[1]; S = t = 0
            for ty in (0, 1):
                g = 1 if ty or not damp else .5+.5*np.exp(-(q/2.2)**2)
                f.write('U %d %d %.10g\n' % (ty, s, g*u-(.25+.25*ty)*ct)); f.write('Y %d %d %.10g\n' % (ty, s, g*y))
                if S: f.write('S %d %d %.10g\nT %d %d %.10g\n' % (ty, s, g*S, ty, s, g*t))
if __name__ == '__main__': write(int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], len(sys.argv) > 4)
