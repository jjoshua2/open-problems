"""The column inequalities against exact energies of small cells (up to 20 sites, seconds).   python3 check_columns.py"""
import functools
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))


@functools.lru_cache(maxsize=None)
def energy(W, M, ring_w, ring_m, h):
    out = subprocess.run([os.path.join(HERE, "build", "exact"), str(W), str(M), str(int(not ring_w)), str(int(not ring_m)), h], capture_output=True, text=True, check=True)
    return float(out.stdout.split()[6])


least = {}
def note(what, slack):
    least[what] = min(least.get(what, (1e9, 0))[0], slack), least.get(what, (0, 0))[1] + 1
    assert slack > -1e-7, (what, slack)


for h in ("1", "2", "3", "4"):
    for W, ring in ((1, 0), (2, 0), (3, 0), (4, 0), (3, 1), (4, 1)):
        top = 20 // W
        f = lambda M: energy(W, M, ring, 0, h)
        g = lambda P: energy(W, P, ring, 1, h)
        for a in range(1, top):
            for b in range(a, top):
                if 2 * b <= top:
                    note("open: f(a+b) >= [f(2a)+f(2b)]/2", f(a + b) - (f(2 * a) + f(2 * b)) / 2)
                    if a >= 2:
                        note("ring: g(a+b) >= [g(2a)+g(2b)]/2", g(a + b) - (g(2 * a) + g(2 * b)) / 2)
        for n in (2, 4):
            if 2 * n <= top:
                note("open from half and ring: f(2n) >= [2f(n)+g(2n)]/2", f(2 * n) - f(n) - g(2 * n) / 2)
        for P in range(4, top - 1, 2):
            note("ring energy per column grows with P", g(P + 2) / (P + 2) - g(P) / P)
        for M in range(2, top + 1):
            for m in range(2, M + 1, 2):
                P = top // 2 * 2
                if P >= 4:
                    note("f(M) >= f(m) + (M-m) g(P)/P, also odd M", f(M) - f(m) - (M - m) * g(P) / P)
    for L in (3, 4):
        s, e = energy(2, 8, 0, 1, h) / 8, energy(4, 4, 1, 1, h) / 16
        note("open square L = 3, 4 from m = 2", energy(L, L, 0, 0, h) - energy(2, 2, 0, 0, h) - 2 * (L - 2) * s - (L - 2)**2 * e)
for k, (v, n) in least.items():
    print(f"{k}: {n} cases, least slack {v:.6f}")
