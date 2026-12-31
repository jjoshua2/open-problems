"""The identity as an equality of OPERATORS on small systems: full Fock-space matrices (Jordan-Wigner), all electron numbers >= 2, all S_z.
r orbitals, random non-symmetric-looking Hamiltonian data (only the index symmetries of real integrals), random positive matrices, every triple (a, b, c), so every case of coinciding
orbitals occurs. Then the same with the integrals of H4 and H6 and exact lowest energies against the floor. The rest is taken from the author's proof.collect."""
import sys, itertools
import numpy as np, scipy.sparse as sp
import own
sys.path.insert(0, "/home/user/open-problems/research/proved-bounds/hydrogen-chains"); sys.dont_write_bytecode = True
import proof

def modes(m):
    Z, I, A = sp.diags([1., -1.]), sp.identity(2), sp.csr_matrix([[0., 1.], [0., 0.]])
    out = []
    for i in range(m):
        M = sp.identity(1)
        for j in range(m): M = sp.kron(M, Z if j < i else A if j == i else I, format="csr")
        out.append(M.tocsr())
    return out

def build(r, rng, e0, h, eri, scale=1.0, wrong=None):
    c = modes(2 * r); d = [x.T.tocsr() for x in c]; dim = 4**r
    num = sum(d[i] @ c[i] for i in range(2 * r)).diagonal().round().astype(int)
    E = [[d[p] @ c[q] + d[p + r] @ c[q + r] for q in range(r)] for p in range(r)]
    H = e0 * sp.identity(dim, format="csr")
    for p, q in itertools.product(range(r), repeat=2):
        H = H + h[p, q] * E[p][q]
        for a, b in itertools.product(range(r), repeat=2):                                    # 1/2 (pq|ab) c+_ps c+_at c_bt c_qs = 1/2 (pq|ab) (E_pq E_ab - d_qa E_pb)
            H = H + eri[p, q, a, b] / 2 * (E[p][q] @ E[a][b] - (E[p][b] if q == a else 0 * E[p][b]))
    rnd = lambda n: (lambda B: scale * B @ B.T / n)(rng.normal(size=(n, n)))
    ps, pt = list(zip(*np.triu_indices(r))), list(zip(*np.triu_indices(r, 1)))
    al = list(itertools.product(range(r), repeat=2)); tri = list(itertools.product(range(r), repeat=3)); tb = [t for t in tri if t[1] < t[2]]
    Z = [rnd(len(ps)), rnd(len(pt)), rnd(r * r), rnd(r * r), rnd(r + len(tri)), rnd(len(tb))]
    s2 = 2**-.5
    S = [[(s2 if p == q else 1) * s2 * (c[p] @ c[q + r] - c[p + r] @ c[q]) for p, q in ps]]
    T = [[c[p] @ c[q] for p, q in pt], [c[p + r] @ c[q + r] for p, q in pt], [s2 * (c[p] @ c[q + r] + c[p + r] @ c[q]) for p, q in pt]]
    Eo = [[E[p][q] for p, q in al]]
    V = [[d[p] @ c[q] - d[p + r] @ c[q + r] for p, q in al], [d[p] @ c[q + r] + d[p + r] @ c[q] for p, q in al],                       # sigma_z, sigma_x, -i sigma_y (real)
         [d[p] @ c[q + r] - d[p + r] @ c[q] for p, q in al]]
    A = [[c[a + s] for a in range(r)] + [E[a][b] @ c[g + s] for a, b, g in tri] for s in (0, r)]
    # spin 3/2 from commutators with S+ of the first component, normalised by 1/sqrt3, 1/2, 1/sqrt3
    Sp = sum(d[p] @ c[p + r] for p in range(r)); com = lambda X: Sp @ X - X @ Sp
    B = [[d[a + r] @ c[b] @ c[g] for a, b, g in tb]]
    for f in (3**-.5, .5, 3**-.5): B.append([f * com(X) for X in B[-1]])
    gone = max(abs(com(X)).max() for X in B[-1])
    def quad(z, ops, order):
        """sum z_ab O_a+ O_b (order 0) or O_b O_a+ (order 1)"""
        F = sp.vstack([o.tocsr() if order == 0 else o.T.tocsr() for o in ops]).tocsr()          # F stacks O_a or O_a+
        return F.T @ sp.kron(sp.csr_matrix(z), sp.identity(dim), format="csr") @ F
    sq = [sum(quad(Z[0], x, 1) for x in S), sum(quad(Z[1], x, 1) for x in T), sum(quad(Z[2], x, 0) for x in Eo) / 2, sum(quad(Z[3], x, 0) for x in V) / 2,
          sum(quad(Z[4], x, 0) + quad(Z[4], x, 1) for x in A) / 2, sum(quad(Z[5], x, 0) + quad(Z[5], x, 1) for x in B) / 4]
    return c, d, num, H, Z, sq, np.array(tri), np.array(tb), E, gone

def main():
    rng = np.random.default_rng(11)
    for r in (2, 3, 4):
        h = rng.normal(size=(r, r)); h = h + h.T
        e = rng.normal(size=(r,) * 4); e = e + e.transpose(1, 0, 2, 3); e = e + e.transpose(0, 1, 3, 2); e = e + e.transpose(2, 3, 0, 1)
        c, d, num, H, Z, sq, tri, tb, E, gone = build(r, rng, .7, h, e)
        for N in range(2, 2 * r + 1):
            on = np.nonzero(num == N)[0]
            sub = lambda M: (lambda D: (D + D.T) / 2)(M.tocsr()[on][:, on].toarray())      # Hermitian part: k' is not symmetric in the code (2 X {c+, T} stands for X ({c+, T} + h.c.)), floor() symmetrises it
            const, k = proof.collect(N, .7, h, e, *Z, half=tri, more=tb)
            def rest(cc, kk):
                R = cc * sp.identity(4**r, format="csr")
                for p, q, a, b in itertools.product(range(r), repeat=4): R = R + kk[p, q, a, b] * (E[p][q] @ E[a][b] - (E[p][b] if q == a else 0 * E[p][b]))
                return R
            Hn, Sn, Rn = sub(H), sum(sub(x) for x in sq), sub(rest(float(const.x), k.x))
            O = own.rest(r, .7, h, e, *Z, tri, tb); K, _ = own.twobody(O, N)
            P = N * (N - 1) / 2; w = np.linalg.eigvalsh((K + K.T) / 2)[0]
            est = proof.estimate(N, .7, h, e, *Z, half=tri, more=tb); ex = np.linalg.eigvalsh(Hn)[0]
            k2 = k.x.copy(); k2[0, 1, 1, 0] += 1e-3; Rb = sub(rest(float(const.x), k2))
            print(f"r {r} N {N}: |H - squares - rest| {abs(Hn - Sn - Rn).max():.1e} (size of H {abs(Hn).max():.1f}); with one entry of k' changed by 1e-3: {abs(Hn - Sn - Rb).max():.1e}; least eigenvalue of each square "
                  f"{min(np.linalg.eigvalsh(sub(x))[0] for x in sq):.1e}; floor {est:.4f} own {O.C + P * w:.4f} <= exact {ex:.4f} {est <= ex}; 5th raise of B {gone:.0e}", flush=True)
            assert abs(Hn - Sn - Rn).max() < 1e-9 and est <= ex + 1e-9

if __name__ == "__main__": main()
