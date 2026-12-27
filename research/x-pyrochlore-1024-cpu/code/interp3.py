import numpy as np, itertools
from fourier import blocks, assemble
def dirichlet(delta, L):
    # sum_{m=-(L-1)/2}^{(L-1)/2} exp(2 pi i m delta) / L, delta in cycles
    s = np.sin(np.pi * delta)
    out = np.ones_like(delta, dtype=float)
    nz = np.abs(s) > 1e-12
    out[nz] = np.sin(np.pi * L * delta[nz]) / (L * s[nz])
    return out
def interp_real(B, small, big):
    small = tuple(small); big = tuple(big)
    cs = list(itertools.product(*map(range, small)))
    cb = list(itertools.product(*map(range, big)))
    # source displacements centered
    def cent(d, L):
        return d if d <= L/2 else d - L
    out = np.zeros(tuple(big) + (16, 16))
    for n in cb:
        acc = np.zeros((16, 16))
        for d in cs:
            w = 1.0
            for a in range(3):
                delta = (cent(n[a], big[a]) - cent(d[a], small[a])) / small[a]
                w *= dirichlet(np.array([delta]), small[a])[0]
            acc += w * B[d]
        out[n] = acc
    return out
if __name__ == '__main__':
    src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
    Bs = blocks(src, (3,3,3))
    B3 = interp_real(Bs, (3,3,3), (3,3,3))
    print('self', np.abs(assemble(B3,(3,3,3)) - src).max())
    B6 = interp_real(Bs, (3,3,3), (6,6,6))
    for d in itertools.product(range(3), repeat=3):
        dd = tuple(2*x for x in d)
        print(d, '%.3g' % np.abs(B6[d] - Bs[d]).max())
