"""The tilted square of 288 sites: neighbours against the point set with edge vectors (12, 12) and (-12, 12), wave vectors, and tables on plain cells unchanged."""
import numpy as np, hubbf as H, pbf, cbf
def tilted(a, b):
    n = a * a + b * b; fr = lambda x, y: (x * a + y * b, -x * b + y * a); red = lambda x, y: (x - (fr(x, y)[0] // n) * a + (fr(x, y)[1] // n) * b, y - (fr(x, y)[0] // n) * b - (fr(x, y)[1] // n) * a)
    p = sorted((x, y) for x in range(-a - b, a + b + 1) for y in range(-a - b, a + b + 1) if red(x, y) == (x, y)); assert len(p) == n; return p, red
if __name__ == "__main__":
    l = H.Lattice(12, 24, 8); p, red = tilted(12, 12); ix = {q: i for i, q in enumerate(p)}; q = np.array([ix[red(int(x), int(y))] for x, y in zip(l.x, l.y)]); assert len(set(q)) == 288
    for c, (dx, dy) in enumerate([(0, 1), (0, -1), (1, 0), (-1, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)]): assert all(q[l.nb[i, c]] == ix[red(int(l.x[i]) + dx, int(l.y[i]) + dy)] for i in range(288))
    k = H.momenta(12, 24); ph = np.exp(1j * (np.stack([l.x, l.y], 1) @ k.T)); assert np.allclose(ph.conj().T @ ph, 288 * np.eye(288)); assert np.allclose(np.exp(1j * k @ [12, 12]), 1) and np.allclose(np.exp(1j * k @ [-12, 12]), 1)
    h = pbf.hop(H.Lattice(12, 24)); assert np.allclose(np.sort(np.linalg.eigvalsh(-h)), np.sort(-2 * np.cos(k).sum(1))); dx, dy = H.offsets(H.Lattice(12, 24)); assert (dx ** 2 + dy ** 2).max() == 144 and np.allclose(h, abs(dx) + abs(dy) == 1)
    g = cbf.Geo(12, 24, 6, 0, 4); d = pbf.disp(12, 24, 4); assert len(d) == 41; [np.testing.assert_array_equal(np.sort(f), np.arange(288)) for f, *_ in g.sym + g.uni]
    for f, *_ in g.sym + g.uni: assert np.allclose(h[np.ix_(f, f)], h)
    for lx, ly in ((6, 16), (12, 12), (8, 24)): x, y = H.Lattice(lx, ly).x, H.Lattice(lx, ly).y; a, b = H.near(lx, ly, x, y); assert ((a % lx == x) & (b % ly == y)).all(); assert np.allclose(H.momenta(lx, ly), 2 * np.pi * np.stack([x / lx, y / ly], 1))
    print("geometry ok; free energy per site, 120+120", 2 * np.sort(-2 * np.cos(k).sum(1))[:120].sum() / 288, "levels at the edge", np.sort(-2 * np.cos(k).sum(1))[117:123].round(4))
