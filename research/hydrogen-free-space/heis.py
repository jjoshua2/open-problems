"""Rule without fit: far-apart atoms form an open Heisenberg chain whose coupling comes from the H2 molecule alone.
E_N(R) = -N/2 + sum_bonds [ (E_S + 3 E_T)/4 + 1 + J <S.S>_bond ],  J = E_T - E_S of H2 at the same R, plus the
second-neighbour pair energy (E_S+3E_T)/4+1 at 2R and J(2R) <S.S>_2."""
import numpy as np, json
from pyscf import gto, scf, ao2mo, ao2mo as _a
import scipy.sparse as sp, scipy.sparse.linalg as sla
def h2(R, basis="aug-cc-pvtz"):
    m = gto.M(atom=f"H 0 0 0; H 0 0 {R}", unit="B", basis=basis, verbose=0); mf = scf.RHF(m).run()
    c = mf.mo_coeff; n = c.shape[1]; h = c.T@mf.get_hcore()@c; e = ao2mo.kernel(m, c)
    e = ao2mo.restore(1, e, n); iu, ju = np.triu_indices(n); it, jt = np.triu_indices(n, 1); d = np.eye(n); out = []
    for (a, b), sg in (((iu, ju), 1), ((it, jt), -1)):                       # symmetric and antisymmetric pairs
        nm = 1/np.sqrt(1.+(a == b)*(sg == 1)); f = lambda p, q: (h[np.ix_(a, p)]*d[np.ix_(b, q)]+d[np.ix_(a, p)]*h[np.ix_(b, q)]
            + e[a[:, None], p[None], b[:, None], q[None]])
        H = (f(a, b)+sg*f(b, a))*nm[:, None]*nm[None]
        out.append(sla.eigsh(H, k=1, which="SA")[0][0]+m.energy_nuc())
    return out
def heis(N):
    dim = 1 << N; st = np.array([s for s in range(dim) if bin(s).count("1") == N//2]); ix = -np.ones(dim, int); ix[st] = np.arange(len(st))
    H = sp.csr_matrix((len(st),)*2)
    d = np.zeros(len(st)); rows, cols = [], []
    for i in range(N-1):
        a, b = (st >> i) & 1, (st >> (i+1)) & 1; d += np.where(a == b, .25, -.25)
        k = np.flatnonzero(a != b); f = st[k] ^ ((1 << i) | (1 << (i+1))); rows += [ix[f]]; cols += [k]
    r, c = np.concatenate(rows), np.concatenate(cols); H = sp.csr_matrix((np.full(len(r), .5), (r, c)), shape=H.shape)+sp.diags(d)
    e, v = sla.eigsh(H, k=1, which="SA"); v = v[:, 0]
    s2 = sum(3*np.sum(v*v*np.where(((st >> i) & 1) == ((st >> (i+2)) & 1), .25, -.25)) for i in range(N-2))
    s1 = [3*np.sum(v*v*np.where(((st >> i) & 1) == ((st >> (i+1)) & 1), .25, -.25)) for i in range(N-1)]
    return e[0], s2, s1
if __name__ == "__main__":
    N = 10; e1, s2, s1 = heis(N); print("Heisenberg open 10:", e1, s2); bar = {2.0:-.563651,2.4: -.551409, 2.8: -.537056, 3.2: -.524468, 3.6: -.514968}
    lit = {2.4:-.551968,2.8:-.537651,3.2:-.525120,3.6:-.516120}
    for R in (2.4, 2.8, 3.2, 3.6):
        a, b = h2(R), h2(2*R); J, J2 = a[1]-a[0], b[1]-b[0]; V, V2 = (a[0]+3*a[1])/4+1, (b[0]+3*b[1])/4+1
        E = -N/2+(N-1)*V+J*e1; Ef = E+(N-2)*V2+J2*s2
        print(R, "J", round(J, 5), "rule nn", round(E/N, 5), "nn+nnn", round(Ef/N, 5), "listed", bar[R], "CBS extrap", lit[R])
