"""Own recomputation of a floor from the stored matrices.  python3 cellrun.py NAME ...
From the author: certify.load (the stored matrices and the lists of triples: any positive matrices are allowed) and, for comparison only, proof.py.
Two floors: (a) own lift of the stored matrices, own bound for everything; (b) own expansion with the author's lifted matrices, to compare with his number.
Positivity is proved a posteriori: M - s = L L' + E with the residual E computed and its own rounding bounded, so nothing is assumed about the Cholesky routine."""
import sys, time, re
import own
import numpy as np
sys.path.insert(0, "/home/user/open-problems/research/proved-bounds/hydrogen-chains"); sys.dont_write_bytecode = True
from pyscf import gto
u = 2.0**-53

def integrals(name):
    """Own integrals: no screened ao2mo, plain transformation of the full (mu nu|la si); own nuclear repulsion."""
    m = re.fullmatch(r"chain_(\d+)_O_R([\d.]+)_(\w+)", name); n, R = int(m[1]), float(m[2])
    mol = gto.M(atom="; ".join(f"H 0 0 {i * R!r}" for i in range(n)), unit="Bohr", basis={"sto3g": "sto-3g", "sto6g": "sto-6g"}[m[3]], verbose=0)
    S = mol.intor("int1e_ovlp"); w, U = np.linalg.eigh(S); X = U @ np.diag(w**-.5) @ U.T
    h = X.T @ (mol.intor("int1e_kin") + mol.intor("int1e_nuc")) @ X
    g = mol.intor("int2e", aosym="s1")
    for _ in range(4): g = np.tensordot(g, X, (0, 0))
    e0 = sum(1 / (R * (j - i)) for i in range(n) for j in range(i + 1, n))
    return n, e0, (h + h.T) / 2, g

def low(M):
    """Rigorous lower bound of the least eigenvalue of the symmetric matrix M (doubles)."""
    n = len(M); t = np.linalg.eigvalsh(M)[0]; big = abs(M).max()
    d = 1e-14 * n * big
    while True:
        s = t - d; A = M.copy(); A[np.diag_indices(n)] -= s
        try: L = np.linalg.cholesky(A)
        except np.linalg.LinAlgError: d *= 4; continue
        E = A - L @ L.T; a = abs(L)
        return s - (np.linalg.norm(E) + 1.1 * (n + 5) * u * np.linalg.norm(a @ a.T) + 4 * u * n**.5 * (abs(M).max() + abs(s))) * 1.001

def psd(Z):
    Z = (Z + Z.T) / 2; w = low(Z)
    d = max(0., -w) + 1e-15 * abs(Z).max() * 10
    M = Z.copy(); M[np.diag_indices(len(M))] += d
    return M, w

def load(name, r):
    import certify
    return certify.load(name, r, np.arange(r)[::-1])

def floors(N, r, O):
    K, aK = own.twobody(O, N); P = N * (N - 1) / 2
    K = (K + K.T) / 2; l = low(K)
    err = 1.1 * u * (O.cnt + 4 * r + 200) * np.linalg.norm(aK); errC = 1.1 * u * (O.cnt + 200) * O.aC
    return O.C + P * l, P * err + errC + 1e-15 * (abs(O.C) + P * abs(l)), K, l

if __name__ == "__main__":
    import model, proof
    for name in sys.argv[1:]:
        t = time.time()
        N, e0, h, eri = integrals(name); r = len(h); P = N * (N - 1) / 2
        N2, e2, h2, eri2, _ = model.integrals(name)
        print(f"{name}: N {N} orbitals {r}; E_nuc {e0:.10f}; own - author's integrals: E_nuc {abs(e0 - e2):.1e} h {abs(h - h2).max():.1e} (pq|rs) {abs(eri - eri2).max():.1e}", flush=True)
        Z, tr = load(name, r); assert N == N2
        half, more = tr["half"], tr["more"]
        allow = 1e-11 * 1.01 * (1 + N * r + P * r * (r + 1))
        Zl = [psd(z) for z in Z]
        O = own.rest(r, e0, h, eri, *(z for z, _ in Zl), half, more); a, ea, K, l = floors(N, r, O)
        up = O.pid[np.triu_indices(r, 1)]; dn = up * 0 + O.pid[tuple(x + r for x in np.triu_indices(r, 1))]
        print(f"   sizes {[len(z) for z in Z]}; least eigenvalues of the stored matrices {' '.join(f'{w:.1e}' for _, w in Zl)}; rest: up-up minus down-down {abs(K[np.ix_(up, up)] - K[np.ix_(dn, dn)]).max():.1e}\n"
              f"   (a) own lift: const {O.C:.6f}, least eigenvalue {l:.9f}, floor {a:.7f}, rounding {ea:.1e}, allowance {allow:.1e}: PROVED {a - ea - allow:.7f} total, {(a - ea - allow) / N:.8f} per atom", flush=True)
        Zb = [proof.lifted(z) for z in Z]
        O = own.rest(r, e0, h, eri, *Zb, half, more); b, eb, K, l = floors(N, r, O)
        au = proof.floor(N2, e2, h2, eri2, *Z, **tr)
        print(f"   (b) author's lifted matrices (least eigenvalues proved here > {min(low(z) for z in Zb):.1e}): own floor {b:.8f}, author's {au:.8f}, difference {b - au:.1e}; with allowance {b - eb - allow:.7f} / {au - proof.allowance(N, r, 1e-11):.7f};  {time.time() - t:.0f} s", flush=True)
