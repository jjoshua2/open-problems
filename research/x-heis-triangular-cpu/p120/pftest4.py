import numpy as np, sys
sys.path.insert(0, '../src')
from ed import cluster, hamiltonian
from ansatz import hopping, proj_f, det_amp
from coplanar import *
from pf import pfaffian

def amp_pf2(F, S, mode):
    N = S.shape[1]
    out = np.zeros(len(S), complex)
    for k, s in enumerate(S):
        ups = [i for i in range(N) if s[i] > 0]
        dns = [i for i in range(N) if s[i] < 0]
        if mode == 'site':
            orbs = [2 * i + (0 if s[i] > 0 else 1) for i in range(N)]
            sign = 1
        elif mode == 'updn':
            orbs = [2 * i for i in ups] + [2 * i + 1 for i in dns]
            # permutation sign from site order to updn order
            seq = []
            for i in range(N):
                seq.append(('u', i) if s[i] > 0 else ('d', i))
            target = [('u', i) for i in ups] + [('d', i) for i in dns]
            # compute sign of permutation
            pos = {v: n for n, v in enumerate(seq)}
            perm = [pos[v] for v in target]
            sign = 1
            perm = perm[:]
            for a in range(len(perm)):
                while perm[a] != a:
                    b = perm[a]
                    perm[a], perm[b] = perm[b], perm[a]
                    sign = -sign
        sub = F[np.ix_(orbs, orbs)]
        out[k] = sign * pfaffian(sub)
    return out

Lx, Ly, bc = 3, 4, 'P'
co, b = cluster(Lx, Ly, bc); N = 12
st, H = hamiltonian(N, b)
S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
hop = np.real(hopping(co, b, Lx, Ly, bc, 'pi', 1, -1))
z = np.zeros(N)
f = proj_f(hop)[0]
E = lambda p: (np.vdot(p, H @ p) / np.vdot(p, p)).real / N
for marsh in (True, False):
    print('det marsh', marsh, E(det_amp(f, S, marsh)))
for delta in [1e-3, 1e-2]:
    P = delta * np.eye(N)
    h, D = assemble(N, hop, z, z, z, P)
    F, ev = bdg_F(h, None, None, D)
    for mode in ['site', 'updn']:
        ppf = amp_pf2(F, S, mode)
        print('delta', delta, mode, 'E %.6f' % E(ppf))
        for marsh in (True, False):
            psi = det_amp(f, S, marsh)
            ok = np.abs(psi) > 1e-8 * np.abs(psi).max()
            r = ppf[ok] / psi[ok]
            print('   vs marsh', marsh, 'rel spread', np.max(np.abs(r / np.median(r) - 1)))
