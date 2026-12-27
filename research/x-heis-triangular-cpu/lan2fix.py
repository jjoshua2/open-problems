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
Hd = H.toarray()
nb = len(b)
ok = np.abs(psi) > 1e-10 * np.abs(psi).max()

def energy(c1, c2, wcut):
    Gn = 1 + c1 * P['En'] + c2 * P['Qn']
    W = T[:, :nb, 2]
    bad = np.abs(W) > wcut
    # if neighbor unreliable, drop c2 part: use one-step there? better drop whole? 
    Gn = np.where(bad, 1 + c1 * P['En'], Gn)
    G0 = 1 + c1 * P['E0'] + c2 * P['Q0']
    HPhi = P['diag'] * G0 + (P['h'] * Gn).sum(1)
    Phi = psi * G0
    m = np.sum(Phi[ok] * (psi * HPhi)[ok]) / np.sum(Phi[ok] ** 2) / N
    return m, bad.mean()

for c1, c2 in [(0.25, 0.0), (0.2, 0.005), (0.25, 0.01), (0.3, 0.01), (0.2, 0.02), (0.15, -0.005)]:
    Hpsi = Hd @ psi
    Phi = psi + c1 * Hpsi + c2 * (Hd @ Hpsi)
    ex = np.dot(Phi, Hd @ Phi) / np.dot(Phi, Phi) / N
    line = f'c1 {c1} c2 {c2} exact {ex:.6f}'
    for wcut in [1e3, 1e4, 1e6, 1e99]:
        m, fr = energy(c1, c2, wcut)
        line += f' | cut {wcut:.0e}: {m:.6f}'
    print(line)
