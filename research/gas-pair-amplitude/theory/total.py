"""Total amplitude of single lifts of two unlike electrons in a trained state against ring theory and first-order perturbation theory.
N amplitude = u + y (x+x') - s (x^2+x'^2) + t x x' + L,  x = k.g, x' = -l.g.  usage: total.py N_up rs params.txt"""
import sys, itertools, numpy as np
from collections import defaultdict
from coef import contact
from lifts import channels, riccati
n1, rs = int(sys.argv[1]), float(sys.argv[2]); N = 2*n1; p = defaultdict(float); lift = {}
for l in open(sys.argv[3]):
    w = l.split()
    if l[0] == '#': continue
    if w[0] in 'UYST': p[w[0], int(w[1]), int(w[2])] = float(w[3])
    if w[0] == 'L': lift[tuple(map(int, w[1:7]))] = float(w[7])
L = (4*np.pi*N/3)**(1/3); b = 2*np.pi/L; sq = lambda a: sum(c*c for c in a)
W = sorted(itertools.product(range(-5, 6), repeat=3), key=lambda a: (sq(a), a)); occ = W[:n1]; kf = sq(occ[-1]); emp = {a for a in W[n1:] if sq(a) < 8+kf}
stars = sorted({(sq(a), tuple(sorted(map(abs, a), reverse=True))) for a in W if 0 < sq(a) <= 50}, key=lambda s: (s[0], sorted(s[1], reverse=True)))
key = lambda s: (s[0], tuple(sorted(s[1], reverse=True)))
ix = {s: i for i, s in enumerate(sorted(stars, key=key))}
ring = {}
for q, qv, d in channels(N, 3, 40)[0]:
    u, c = np.unique(d, return_counts=True); T = riccati(u, 2.0*c, 4*np.pi/q/q/L**3*rs); ring[tuple(sorted(qv, reverse=True))] = (u, N*T)
cc = {}
if len(sys.argv) > 4:
    for l in open(sys.argv[4]):
        w = l.split(); w9 = tuple(map(int, w[:9]))
        if w[9] == '1': cc[w9] = float(w[10])
out = {}
for k in occ:
    for l in occ:
        for K in emp:
            Q = tuple(x+y-z for x, y, z in zip(k, l, K)); D = sq(K)+sq(Q)-sq(k)-sq(l)
            if Q not in emp or D > 4: continue
            q = tuple(x-y for x, y in zip(K, k)); x2 = tuple(x-y for x, y in zip(Q, k)); one, two = sorted([(sq(k), sq(K)), (sq(l), sq(Q))]); c = (one[0], two[0], one[1], two[1], sq(q), sq(x2))
            if c in out: continue
            s = tuple(sorted(map(abs, q), reverse=True)); i = ix[(sq(q), s)]; g = np.array(q)/np.sqrt(sq(q)); x, y = b*np.dot(k, g), -b*np.dot(l, g); qq = b*np.sqrt(sq(q))
            sm = p['U', 1, i]+.5*contact(qq, L)*N/L**3*rs+p['Y', 1, i]*(x+y)-p['S', 1, i]*(x*x+y*y)+p['T', 1, i]*x*y
            u, T = ring[s]; d1, d2 = qq*qq/2+qq*x, qq*qq/2+qq*y; r = T[np.argmin(abs(u-d1)), np.argmin(abs(u-d2))]
            out[c] = (D, sq(q), sm, lift.get(c, 0.), r, -3*rs/qq**2/(D*b*b/2), cc.get(k+l+K, np.nan))
print('class                D q2 | smooth  lift  total | ring theory | first order | total/first  ring/first | coupled cluster, total/cc')
for c, (D, q2, sm, li, r, f, t) in sorted(out.items(), key=lambda a: a[1][:2]): print('(%d,%d)>(%d,%d) q %d/%d  %d %d | %7.4f %7.4f %7.4f | %7.4f | %7.4f | %.2f %.2f | %7.4f %.2f' % (*c, D, q2, sm, li, sm+li, r, f, (sm+li)/f, r/f, t, (sm+li)/t))
