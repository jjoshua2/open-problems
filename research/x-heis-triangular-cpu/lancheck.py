import numpy as np, sys
sys.path.insert(0, 'src')
import pair, second
from ed import cluster, hamiltonian
from ansatz import *
from rew import prep
Lx, Ly, bc = 4, 4, 'O'
co, b = cluster(Lx, Ly, bc); N = 16
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
f = np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0])
psi = det_amp(f, S, True).real
c = pair.Cell(N, b, 1.0, np.ascontiguousarray(f))
nr = second.near(c, -1)
T = second.table2(c, nr, np.ascontiguousarray(S.astype(np.int32)))
P = prep(T, S, b)
nb = len(b)
Hd = H.toarray()

def dressed_exact(c1, c2):
    Hpsi = Hd @ psi
    H2 = Hd @ Hpsi
    Phi = psi + c1 * Hpsi + c2 * H2
    return np.dot(Phi, Hd @ Phi) / np.dot(Phi, Phi) / N, Phi

def dressed_table(c1, c2):
    # amplitudes relative? compute Phi and H Phi from table, using psi scale unknown. Use ratios times psi.
    # Phi(x) = psi(x) * (1 + c1 EL + c2 Q) but if psi=0 use limit.
    E0, Q0 = P['E0'], P['Q0']
    scale = psi
    Phi = scale + c1 * scale * E0 + c2 * scale * Q0
    # neighbor contributions
    HPhi = P['diag'] * Phi
    for bi_, (i, j) in enumerate(b):
        anti = Xanti = S[:, i] != S[:, j]
        rb = np.zeros(len(S))
        # h = 0.5 * psi'/psi => psi'/psi = 2 h
        r = 2 * P['h'][:, bi_]
        phin = scale * r * (1 + c1 * P['En'][:, bi_] + c2 * P['Qn'][:, bi_])
        HPhi = HPhi + np.where(anti, 0.5 * phin, 0)
    return Phi, HPhi

for c1, c2 in [(0,0), (0.1,0), (0.2,0), (0.15, 0.01)]:
    ex, Phi = dressed_exact(c1, c2)
    Pt, HPt = dressed_table(c1, c2)
    ok = np.abs(psi) > 1e-12 * np.abs(psi).max()
    print(c1, c2, 'exact %.6f' % ex, 'phi diff', np.max(np.abs(Pt[ok] - Phi[ok]) / (np.abs(Phi[ok]) + 1e-30)), 'nonfinite phi', (~np.isfinite(Pt)).sum(), 'nonfinite H', (~np.isfinite(HPt)).sum())
    m = np.nansum(Pt * HPt) / np.nansum(Pt * Pt) / N
    print('   table energy %.6f' % m)
    # nodes
    nodes = ~ok
    if nodes.any():
        print('   node phi table', Pt[nodes][:3], 'exact', Phi[nodes][:3])
print('---- scan exact c1')
for c1 in np.linspace(-0.1, 0.4, 11):
    ex, Phi = dressed_exact(c1, 0)
    print('c1 %.2f exact %.6f' % (c1, ex))
Pt, HPt = dressed_table(0.1, 0)
ex, Phi = dressed_exact(0.1, 0)
HPhi = Hd @ Phi
ok = np.abs(psi) > 1e-12 * np.abs(psi).max()
d = np.abs(HPt - HPhi)
idx = np.argsort(-np.where(np.isfinite(d), d, 1e99))
for k in idx[:6]:
    print(k, 'ok', ok[k], 'psi', psi[k], 'HPt', HPt[k], 'true', HPhi[k], 'Phi', Phi[k], 'Pt', Pt[k])
print('---- non-node errors')
for c1, c2 in [(0.1,0),(0.25,0),(0.25,0.01),(0.2,0.02)]:
    Pt, HPt = dressed_table(c1, c2)
    ex, Phi = dressed_exact(c1, c2)
    HPhi = Hd @ Phi
    ok = np.abs(psi) > 1e-10 * np.abs(psi).max()
    print(c1, c2, 'exact %.6f' % ex, 'max Phi rel', np.max(np.abs(Pt[ok]-Phi[ok])/(np.abs(Phi[ok])+1e-300)), 'max HPhi abs', np.max(np.abs(HPt[ok]-HPhi[ok])), 'nonfinite', (~np.isfinite(HPt[ok])).sum())
    m = np.sum(Pt[ok]*HPt[ok]) / np.sum(Pt[ok]*Pt[ok]) / N
    # but weights should be over all configs? non-node only misses node weight of Phi
    mall = np.sum(Phi*HPhi)/np.sum(Phi*Phi)/N
    print('   table nonnode %.6f  exact all %.6f' % (m, mall))
print('---- c2 error locations')
c1, c2 = 0.25, 0.01
Pt, HPt = dressed_table(c1, c2)
ex, Phi = dressed_exact(c1, c2)
HPhi = Hd @ Phi
ok = np.abs(psi) > 1e-10 * np.abs(psi).max()
d = np.abs(HPt - HPhi)
idx = [k for k in np.argsort(-d) if ok[k]][:5]
pos = {int(s): k for k, s in enumerate(st)}
for k in idx:
    print('k', k, 'd', d[k], 'psi', psi[k])
    s = S[k]
    for bi_, (i, j) in enumerate(b):
        if s[i] == s[j]: continue
        y = s.copy(); y[i] = -y[i]; y[j] = -y[j]
        kk = pos[int(sum(1 << q for q in range(N) if y[q] > 0))]
        if abs(psi[kk]) < 1e-8 * np.abs(psi).max():
            print('   neighbor node', bi_, 'psi_n', psi[kk], 'En', P['En'][k, bi_], 'Qn', P['Qn'][k, bi_], 'h', P['h'][k, bi_], 'W', T[k, bi_, 2])
