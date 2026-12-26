"""python grow.py small.npz 2x4x6 out.npz     carry a fitted pair function to a larger cell of the same lattice
Each pair of the large cell takes the value of the pair with the same displacement in the small cell.  Displacements that the small cell has a shorter image of get 0, and ones on its edge are shared between the images."""
import itertools, sys, numpy as np, opt
def grow(f, kind, small, big, sup):
    A, T, _ = opt.GEOM[kind]; A, T = np.array(A), np.array(T); nb = len(T); cs, cb = (list(itertools.product(*map(range, e))) for e in (small, big)); ix = {c: k for k, c in enumerate(cs)}; S, B = np.array(small), np.array(big); im = list(itertools.product((-1, 0, 1), repeat=len(small)))
    if (S % sup).any() or (B % sup).any(): raise ValueError("both cells must hold whole supercells")
    F = np.zeros((len(cb) * nb,) * 2)
    for a, ca in enumerate(cb):
        for b, c in enumerate(cb):
            d = np.array(c) - ca; i0 = np.array(ca) % sup
            for s, t in itertools.product(range(nb), repeat=2):
                L = [np.linalg.norm((d + np.array(k) * B) @ A + T[t] - T[s]) for k in im]; lo = min(L); D = [d + np.array(k) * B for k, l in zip(im, L) if l < lo + 1e-9]; v = 0.
                for e in D:
                    l = [np.linalg.norm((e + np.array(k) * S) @ A + T[t] - T[s]) for k in itertools.product((-2, -1, 0, 1, 2), repeat=len(small))]
                    if min(l) > lo - 1e-9: v += f[ix[tuple(i0 % S)] * nb + s, ix[tuple((i0 + e) % S)] * nb + t] / sum(abs(q - lo) < 1e-9 for q in l)
                F[a * nb + s, b * nb + t] = v / len(D) if len(D) == 1 else v
    return (F + F.T) / 2
if __name__ == "__main__":
    z = np.load(sys.argv[1]); kind, small, sup = str(z["kind"]), tuple(map(int, z["ext"])), tuple(map(int, z["sup"])); big = tuple(map(int, sys.argv[2].split("x"))); F = grow(z["f"], kind, small, big, sup); N, b, *_ = opt.cluster(kind, big); c = opt.pair.Cell(N, b, 1., F); x = c.start(32, 1); x, o, a, _ = c.run(x, opt.pair.HOST, 1, 60, 20, 2, 0, mode=0)
    print(kind, big, "E/N %.5f(%.5f)" % opt.pair.mean_se(o[..., 0] / N)); np.savez(sys.argv[3], f=F, x=x, hist=[], kind=kind, ext=big, sup=sup)
