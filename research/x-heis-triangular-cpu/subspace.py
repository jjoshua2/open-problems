import numpy as np, sys
sys.path.insert(0, '.')
from ed import cluster, hamiltonian
from ansatz import *
from scipy.linalg import eigh

def dist(co, i, j):
    dx = co[j][0]-co[i][0]; dy = co[j][1]-co[i][1]
    X = dx + 0.5*dy; Y = np.sqrt(3)/2*dy
    return X*X+Y*Y

for Lx, Ly, bc in [(4, 4, 'O'), (3, 4, 'O')]:
    co, b = cluster(Lx, Ly, bc); N = Lx * Ly
    st, H = hamiltonian(N, b); Hd = H.toarray()
    S = np.array([[1 if (int(s) >> i) & 1 else -1 for i in range(N)] for s in st], dtype=np.int8)
    psi = det_amp(np.real(proj_f(hopping(co, b, Lx, Ly, bc, 'pi', 1, 1))[0]), S, True).real
    # nn correlation
    nnc = np.zeros(len(S))
    for i, j in b:
        nnc += S[:, i] * S[:, j]
    Jp = psi * nnc
    vecs = {
        'psi': psi,
        'Hpsi': Hd @ psi,
        'H2psi': Hd @ (Hd @ psi),
        'Jpsi': Jp,
        'HJpsi': Hd @ Jp,
    }
    def best(names):
        A = np.stack([vecs[n] for n in names], 1)
        Sm = A.T @ A; Hm = A.T @ (Hd @ A)
        # regularize
        w, U = np.linalg.eigh(Sm)
        keep = w > 1e-10 * w.max()
        Ar = A @ (U[:, keep] / np.sqrt(w[keep]))
        e = np.linalg.eigvalsh(Ar.T @ (Hd @ Ar))
        return e[0] / N
    e0 = np.linalg.eigvalsh(Hd)[0] / N
    print(Lx, Ly, bc, 'exact %.6f' % e0)
    for names in [['psi'], ['psi','Hpsi'], ['psi','Hpsi','H2psi'], ['psi','Jpsi'], ['psi','Jpsi','Hpsi'], ['psi','Jpsi','Hpsi','H2psi','HJpsi']]:
        print('  ', '+'.join(names), '%.6f' % best(names))
