"""Print spin-dependent pair factors u_par(r), u_anti(r) and their difference, plus spin plane-wave coefficients."""
import sys, numpy as np, core
name = sys.argv[1]
kw = dict(a.split('=') for a in sys.argv[2:])
inst, f, par = core.load(name, kw.get('pfile'), kw.get('sfile'))
n = inst['n_sites']; rs = float(inst['params']['rs']); L = np.sqrt(np.pi * n) * rs; Lc = L / 2
P = {k: np.asarray(v) for k, v in par.items()} if isinstance(par, dict) else par
def flat(p, pre=''):
    if isinstance(p, dict):
        for k, v in p.items(): yield from flat(v, pre + k + '/')
    else: yield pre[:-1], np.asarray(p)
P = dict(flat(par))
print(name, 'L', L, 'Lc', Lc, 'keys', list(P))
def ucoeffs(free, gamma, NU=None):
    a0 = free[0]; a1 = (3 * Lc ** 2 * a0 - gamma) / Lc ** 3
    return np.concatenate([free[:1], [a1], free[1:]])
up = [k for k in P if k.endswith('u_par')]; ua = [k for k in P if k.endswith('u_anti')]
if up:
    cp = ucoeffs(P[up[0]], 1 / 3); ca = ucoeffs(P[ua[0]], 1.0)
    print('u coeffs par ', np.array2string(cp, precision=4))
    print('u coeffs anti', np.array2string(ca, precision=4))
    rr = np.linspace(0.01, Lc, 25)
    def u(c, r): return (r - Lc) ** 3 * sum(c[l] * r ** l for l in range(len(c)))
    print('   r/rs    u_par     u_anti    u_par-u_anti')
    for r in rr:
        print('%7.3f %10.4f %10.4f %10.4f' % (r / rs, u(cp, r), u(ca, r), u(cp, r) - u(ca, r)))
for k in P:
    if k.split('/')[-1] in ('p', 'ps', 'w'):
        print(k, np.array2string(P[k], precision=4))
