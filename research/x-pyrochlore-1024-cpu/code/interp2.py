import numpy as np, itertools
from fourier import blocks, bloch, assemble
def freqs(L):
    m = np.arange(L)
    return np.where(m > L/2, m - L, m)
def interp(Bk, small, big, twist=(0,0,0)):
    small = tuple(small); big = tuple(big)
    fs = [freqs(L) for L in small]
    # target momenta in units of 2pi: (n + twist)/big
    out = np.zeros(tuple(big) + (16, 16), complex)
    src_pts = list(itertools.product(*[range(L) for L in small]))
    for n in itertools.product(*[range(L) for L in big]):
        kt = [(n[a] + twist[a]) / big[a] for a in range(3)]
        acc = np.zeros((16, 16), complex)
        wsum = 0
        # Dirichlet kernel interpolation
        for m in src_pts:
            w = 1.0 + 0j
            for a in range(3):
                L = small[a]
                delta = kt[a] - fs[a][m[a]] / L
                # periodic Dirichlet kernel
                if abs(np.sin(np.pi * delta)) < 1e-12:
                    wa = 1.0
                else:
                    wa = np.sin(np.pi * L * delta) / (L * np.sin(np.pi * delta))
                    # phase for even/odd? use complex Dirichlet
                    wa = np.sin(np.pi * L * delta) / (L * np.sin(np.pi * delta)) * np.exp(-1j * np.pi * (L - 1) * delta)
                w *= wa
            acc += w * Bk[m]
        out[n] = acc
    return out
src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
Bk = bloch(blocks(src, (3,3,3)))
Bt = interp(Bk, (3,3,3), (3,3,3))
print('self', np.abs(assemble(Bt, (3,3,3)) - src).max())
