"""Start for a larger cell: ring theory times (trained / theory) of the 14-electron state for the pair function. usage: start.py N_up rs trained14.txt rs14 out.txt"""
import sys, numpy as np
from collections import defaultdict
from coef import theory, contact
n1, rs, f14, r14, out = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5]
srt = lambda th: sorted(th, key=lambda a: (sum(b*b for b in a), sorted(a, reverse=True)))
p = defaultdict(float)
for l in open(f14):
    w = l.split()
    if l[0] != '#' and w[0] in 'UYST': p[w[0], int(w[1]), int(w[2])] = float(w[3])
th, L = theory(7, r14, 24); q0 = []; R = [[], []]
for s, a in enumerate(srt(th)):
    q, m, co = th[a]; ct = contact(q, L)*14/L**3*r14; q0.append(q)
    for ty in (0, 1): R[ty].append((p['U', ty, s]+(.25+.25*ty)*ct)/co[0])
print('ratio of the pair function to theory, like', np.round(R[0], 2)[:12], 'unlike', np.round(R[1], 2)[:12])
qmax = int(24*(n1/7)**(2/3)); th, L = theory(n1, rs, qmax); N = 2*n1
with open(out, 'w') as f:
    f.write('# %d %d %g ring theory with the like/unlike ratios of 14 electrons\n' % (n1, n1, rs))
    for s, a in enumerate(srt(th)):
        q, m, (u, y, S, t) = th[a]; q2 = sum(b*b for b in a); ct = contact(q, L)*N/L**3*rs
        if q2 > 9: y, S, t = y-S*2*np.pi/L, 0, 0
        for ty in (0, 1):
            f.write('U %d %d %.10g\nY %d %d %.10g\n' % (ty, s, u*np.interp(q, q0, R[ty])-(.25+.25*ty)*ct, ty, s, (.8, .9)[ty]*y))
            if S: f.write('S %d %d %.10g\nT %d %d %.10g\n' % (ty, s, (.8, .9)[ty]*S, ty, s, (.8, .8)[ty]*t))
print('stars', len(th), 'largest |n|^2', qmax)
