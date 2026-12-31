"""Full-size check of a stored certificate on explicit states with N electrons and mixed S_z.  python3 states.py NAME [configurations] [seed]
<H> by the Slater-Condon rules between bit strings (no two-body density matrix, no operator algebra); the squares by applying own strings (own.comps) to the bit strings;
the rest const + sum k'[pq|rs] e_pqrs from the author's proof.collect, its expectation from pair vectors c c |state>. Then single numbers are changed."""
import sys, time
import numpy as np, scipy.sparse as sp
import own, cellrun
sys.path.insert(0, "/home/user/open-problems/research/proved-bounds/hydrogen-chains"); sys.dont_write_bytecode = True
import proof

def sgn(n, i): return -1 if bin(n & ((1 << i) - 1)).count("1") & 1 else 1

def strings_on(ops, state):
    """ops: list over operators of lists (factor, ((dag, mode), ...)) ; the last operator acts first. Returns the sparse matrix operator x configuration."""
    at, R, C, V = {}, [], [], []
    for a, op in enumerate(ops):
        for f, word in op:
            for n0, x in state.items():
                n = n0; y = x * f
                for dag, i in word[::-1]:
                    if (n >> i & 1) == dag: break
                    y *= sgn(n, i); n ^= 1 << i
                else: R.append(a); C.append(at.setdefault(n, len(at))); V.append(y)
    return sp.csr_matrix((V, (R, C)), shape=(len(ops), max(1, len(at))))

def quad(Z, ops, state):
    V = strings_on(ops, state)                              # sum Z_ab <O_a psi | O_b psi>
    return float(np.real(((Z @ V) .conj() * V.toarray()).sum())) if False else float(np.real(np.sum(np.asarray((V.conj() @ V.T).todense()) * Z)))

def dagger(ops): return [[(f, tuple((1 - d, i) for d, i in w[::-1])) for f, w in o] for o in ops]

def slater(state, e0, h, g, r):
    """<H> from the Slater-Condon rules; g = (pq|rs)."""
    H1 = lambda i, j: h[i % r, j % r] if i // r == j // r else 0.
    G = lambda i, j, k, l: g[i % r, j % r, k % r, l % r] if i // r == j // r and k // r == l // r else 0.          # [ij|kl]
    occ = {n: [i for i in range(2 * r) if n >> i & 1] for n in state}
    tot = 0
    for n, x in state.items():
        for m, y in state.items():
            I = [i for i in occ[n] if not m >> i & 1]; A = [a for a in occ[m] if not n >> a & 1]
            if len(I) > 2: continue
            if not I: v = e0 + sum(H1(i, i) for i in occ[n]) + .5 * sum(G(i, i, j, j) - G(i, j, j, i) for i in occ[n] for j in occ[n])
            else:
                k, s = n, 1                                 # <m| c+_a (c+_b c_j) c_i |n>
                for i in I: s *= sgn(k, i); k ^= 1 << i
                for a in A[::-1]: s *= sgn(k, a); k ^= 1 << a
                assert k == m
                if len(I) == 1: i, a = I[0], A[0]; v = s * (H1(a, i) + sum(G(a, i, j, j) - G(a, j, j, i) for j in occ[n] if j != i))
                else: i, j = I; a, b = A; v = s * (G(a, i, b, j) - G(a, j, b, i))
            tot += np.conj(y) * x * v
    return float(np.real(tot))

def unpack(comp, dag_pattern):
    """own.comps strings -> list over operators of (factor, word)."""
    n = len(comp[0][0])
    return [[(float(f[i]), tuple((d, int(m[i])) for d, m in zip(dag_pattern, modes))) for f, modes in comp] for i in range(n)]

def random_state(N, r, count, rng, wild):
    base = sum(1 << (p + r * (p % 2)) for p in range(N))
    out = {base}
    while len(out) < count:
        n = int(list(out)[rng.integers(len(out))])
        for _ in range(int(rng.integers(1, 3))):
            occ = [i for i in range(2 * r) if n >> i & 1]
            i = occ[rng.integers(len(occ))]
            a = int(rng.integers(2 * r)) if wild else int(np.clip(i % r + rng.integers(-2, 3), 0, r - 1)) + r * int(rng.integers(2))
            if not n >> a & 1: n ^= 1 << i | 1 << a
        out.add(n)
    x = rng.normal(size=count) + 1j * rng.normal(size=count); x /= np.linalg.norm(x)
    return dict(zip(out, x))

if __name__ == "__main__":
    name = sys.argv[1]; count = int(sys.argv[2]) if len(sys.argv) > 2 else 16; rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 5)
    N, e0, h, eri = cellrun.integrals(name); r = len(h)
    Z, tr = cellrun.load(name, r); Z = [proof.lifted(z) for z in Z]; half, more = tr["half"], tr["more"]
    const, k = proof.collect(N, e0, h, eri, *Z, **tr); const = float(const.x); k = k.x
    floor = const + N * (N - 1) / 2 * min(np.linalg.eigvalsh((M + M.T) / 2)[0] for M in proof.pair_matrices(k))
    ps = np.stack(np.triu_indices(r), 1); pt = np.stack(np.triu_indices(r, 1), 1); al = np.stack([t.ravel() for t in np.indices((r, r))], 1)
    S = [unpack(c, (0, 0)) for c in own.comps(r, "S", ps)]; T = [unpack(c, (0, 0)) for c in own.comps(r, "T", pt)]
    E = [unpack(c, (1, 0)) for c in own.comps(r, "E", al)]; V = [unpack(c, (1, 0)) for c in own.comps(r, "V", al)]
    A = [[[(1., ((0, a + s * r),))] for a in range(r)] + unpack(c, (1, 0, 0)) for s, c in enumerate(own.comps(r, "A", np.asarray(half)))]
    B = [unpack(c, (1, 0, 0)) for c in own.comps(r, "B", np.asarray(more))]
    for wild in (False, True):
        t = time.time(); st = random_state(N, r, count, rng, wild)
        sz = [bin(n & ((1 << r) - 1)).count("1") - N / 2 for n in st]
        EH = slater(st, e0, h, eri, r)
        parts = [quad(Z[0], dagger(S[0]), st), sum(quad(Z[1], dagger(x), st) for x in T), quad(Z[2], E[0], st) / 2, sum(quad(Z[3], x, st) for x in V) / 2,
                 sum(quad(Z[4], x, st) + quad(Z[4], dagger(x), st) for x in A) / 2, sum(quad(Z[5], x, st) + quad(Z[5], dagger(x), st) for x in B) / 4]
        Gam = np.zeros((r * r, r * r), complex)                                  # Gam[(p,a),(q,b)] = sum_st <c+_ps c+_at c_bt c_qs>
        for s in (0, r):
            for u in (0, r):
                W = strings_on([[(1., ((0, b + u), (0, q + s)))] for q in range(r) for b in range(r)], st)
                Gam += np.asarray((W.conj() @ W.T).todense())
        G4 = Gam.reshape((r,) * 4).transpose(0, 2, 1, 3)                          # [p, q, a, b]
        rest = lambda kk: const + float(np.real(np.sum(kk * G4)))
        pairs = float(np.real(np.trace(Gam))) / 2
        R = rest(k)
        print(f"{name} {'far' if wild else 'near'} state: {count} configurations, S_z {min(sz)} to {max(sz)}, trace of the pair matrix {pairs:.6f} (N(N-1)/2 = {N * (N - 1) / 2})\n"
              f"   <H> Slater-Condon {EH:.10f}; squares {' '.join(f'{x:.6f}' for x in parts)}; rest {R:.10f}; H - squares - rest = {EH - sum(parts) - R:.1e}; floor {floor:.6f}  ({time.time() - t:.0f} s)", flush=True)
        assert abs(EH - sum(parts) - R) < 1e-9 and min(parts) > -1e-9
        # changes: one number of the rest; the means of A and B; the pair normalisation of S_pp
        i, j, kk, l = np.unravel_index(np.argmax(abs(G4)), G4.shape); k2 = k.copy(); k2[i, j, kk, l] += 1e-6
        Z4 = Z[4].copy(); q = r + len(half) // 2; Z4[q, q] += 1e-3
        x4 = sum(quad(Z4, x, st) + quad(Z4, dagger(x), st) for x in A) / 2
        print(f"   changed by hand: one k' + 1e-6 -> {EH - sum(parts) - rest(k2):.1e}; one entry of X + 1e-3 -> {EH - sum(parts) + parts[4] - x4 - R:.1e}; B with 1/3 instead of 1/4 -> {EH - sum(parts) - parts[5] / 3 - R:.1e}", flush=True)
