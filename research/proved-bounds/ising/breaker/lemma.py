"""Steps 1 to 3 by numbers. python3 lemma.py random | lattice

random:  E(A|B) >= [E(A|A) + E(B|B)] / 2 for random real symmetric matrices H_A, H_B on 2 to 4 sites (different sizes) and the coupling
         -sum Z_i Z'_i over facing sites; Ising systems with random couplings, X and Z fields; two cuts at once. Controls that break an assumption.
lattice: the column inequalities on exact energies (ed.py) of all cells W x M up to 18 sites, open and ring columns, odd lengths too."""
import functools, itertools, sys
import numpy as np
import ed

X, Z, Y = np.array([[0., 1], [1, 0]]), np.diag([1., -1]), np.array([[0, -1j], [1j, 0]])


def site(op, i, n):
    return np.kron(np.kron(np.eye(2**i), op), np.eye(2**(n - i - 1)))


def glued(HA, HB, cut, sign=-1.0, op=Z):
    """cut: list of (site in A, site in B); lowest energy of H_A + H_B + sign sum op op'."""
    a, b = int(np.log2(len(HA))), int(np.log2(len(HB)))
    H = np.kron(HA, np.eye(2**b)) + np.kron(np.eye(2**a), HB)
    for i, j in cut:
        H = H + sign * np.kron(site(op, i, a), site(op, j, b))
    return np.linalg.eigvalsh(H)[0]


def slack(HA, HB, cA, cB, sign=-1.0, op=Z):
    return glued(HA, HB, list(zip(cA, cB)), sign, op) - (glued(HA, HA, list(zip(cA, cA)), sign, op) + glued(HB, HB, list(zip(cB, cB)), sign, op)) / 2


def ising(rng, n, zfield=1.0):
    H = np.zeros((2**n, 2**n))
    for i, j in itertools.combinations(range(n), 2):
        H += rng.normal() * site(Z, i, n) @ site(Z, j, n)
    for i in range(n):
        H += rng.normal() * site(X, i, n) + zfield * rng.normal() * site(Z, i, n)
    return H


def dense(rng, n, cplx=False):
    M = rng.normal(size=(2**n, 2**n)) + (1j * rng.normal(size=(2**n, 2**n)) if cplx else 0)
    return (M + M.conj().T) / 2


def random_systems(trials=150):
    rng = np.random.default_rng(3)
    table = {}
    def note(name, s):
        t = table.setdefault(name, [0, 0, 1e9]); t[0] += 1; t[1] += s < -1e-9; t[2] = min(t[2], s)
    for _ in range(trials):
        a, b = rng.integers(2, 5, 2)
        c = int(rng.integers(1, min(a, b) + 1))
        cA, cB = list(rng.choice(a, c, replace=False)), list(rng.choice(b, c, replace=False))
        note("any real symmetric matrices, -ZZ across", slack(dense(rng, a), dense(rng, b), cA, cB))
        note("Ising, random couplings and fields X, Z, -ZZ across", slack(ising(rng, a), ising(rng, b), cA, cB))
        note("control: +ZZ across", slack(ising(rng, a), ising(rng, b), cA, cB, sign=1.0))
        note("control: complex matrices", slack(dense(rng, a, True), dense(rng, b, True), cA, cB))
        note("control: -YY across", slack(ising(rng, a), ising(rng, b), cA, cB, op=Y))
    for k, (n, bad, low) in table.items():
        print(f"{k}: {n} systems, violated {bad}, least slack {low:+.5f}", flush=True)


@functools.lru_cache(maxsize=None)
def E(W, M, rw, rm, h):
    return ed.ground(W, M, rw, rm, h, floor=False)[0]["E"] if W * M > 1 else -h


def lattice(most=18):
    table = {}
    def note(name, s, where):
        t = table.setdefault(name, [0, 0, 1e9, None]); t[0] += 1; t[1] += s < -1e-8
        if s < t[2]: t[2], t[3] = s, where
    for h in (0.7, 1.5, 2.0, 3.05, 4.0):
        for W, rw in ((1, 0), (2, 0), (3, 0), (4, 0), (3, 1), (4, 1)):
            top = most // W
            f = lambda M: E(W, M, rw, 0, h)
            g = lambda P: E(W, P, rw, 1, h)              # P >= 3: a true ring
            for a in range(1, top + 1):
                for b in range(a + 1, top + 1):
                    if 2 * b <= top:
                        note("f(a+b) >= [f(2a) + f(2b)] / 2", f(a + b) - (f(2 * a) + f(2 * b)) / 2, (h, W, rw, a, b))
                        if a >= 2: note("g(a+b) >= [g(2a) + g(2b)] / 2, a, b >= 2", g(a + b) - (g(2 * a) + g(2 * b)) / 2, (h, W, rw, a, b))
                        if a == 1: note("control: the same with a = 1 and two plain columns for the ring of 2", g(1 + b) - (f(2) + g(2 * b)) / 2, (h, W, rw, a, b))
            for n in range(2, top // 2 + 1, 2):
                note("f(2n) >= f(n) + g(2n) / 2, n even", f(2 * n) - f(n) - g(2 * n) / 2, (h, W, rw, n))
                note("f(2n) >= 2 f(n) - W", f(2 * n) - 2 * f(n) + W, (h, W, rw, n))
            even = [P for P in range(4, top + 1, 2)]
            for P, Q in zip(even, even[1:]):
                note("g(P) / P grows, P even >= 4", g(Q) / Q - g(P) / P, (h, W, rw, P))
            if top >= 3 and even: note("g(3) / 3 <= g(4) / 4 (odd ring, not proved)", g(4) / 4 - g(3) / 3, (h, W, rw))
            for P in even:
                for M in range(2, top + 1):
                    for m in range(1, M):
                        s = f(M) - f(m) - (M - m) * g(P) / P
                        note("f(M) >= f(m) + (M - m) g(P) / P, m " + ("even" if m % 2 == 0 else "odd (not proved)"), s, (h, W, rw, m, M, P))
        # open squares and rectangles from m = 2: strips of 2 from rings, interior from the 4 x 4 torus
        e = E(4, 4, 1, 1, h) / 16
        s = max(E(2, P, 0, 1, h) / P for P in (4, 6, 8))
        for L, K in ((3, 3), (4, 4), (3, 4), (3, 5), (3, 6), (4, 3)):
            note("open L x K >= C(2,2) + (K-2) s(2) + (L-2) [s(2) + (K-2) e]", E(L, K, 0, 0, h) - (E(2, 2, 0, 0, h) + (K - 2) * s + (L - 2) * (s + (K - 2) * e)), (h, L, K))
    for k, (n, bad, low, at) in table.items():
        print(f"{k}: {n} cases, violated {bad}, least slack {low:+.6f} at {at}", flush=True)


if __name__ == "__main__":
    random_systems() if sys.argv[1] == "random" else lattice()
