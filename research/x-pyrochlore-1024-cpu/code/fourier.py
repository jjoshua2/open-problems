import numpy as np, itertools, sys
from lat import pyro
def blocks(f, ext):
    ext = tuple(ext); nb = 16
    cs = list(itertools.product(*map(range, ext)))
    ix = {c: k for k, c in enumerate(cs)}
    # B[d] = f block from cell 0 to cell d
    B = np.zeros(ext + (nb, nb))
    for d in cs:
        B[d] = f[0:nb, ix[d]*nb:(ix[d]+1)*nb]
    return B
def bloch(B):
    return np.fft.fftn(B, axes=(0, 1, 2))
def assemble(Bk, ext):
    ext = tuple(ext); nb = 16
    B = np.fft.ifftn(Bk, axes=(0, 1, 2)).real
    cs = list(itertools.product(*map(range, ext)))
    ix = {c: k for k, c in enumerate(cs)}
    N = len(cs) * nb
    F = np.zeros((N, N))
    for a, ca in enumerate(cs):
        for b, cb in enumerate(cs):
            d = tuple((cb[k] - ca[k]) % ext[k] for k in range(3))
            F[a*nb:(a+1)*nb, b*nb:(b+1)*nb] = B[d]
    return (F + F.T) / 2
def interp_k(Bk, small, big, twist=(0, 0, 0)):
    """trigonometric interpolation of each 16x16 Bloch block from the small k-grid to the big k-grid (optionally shifted by twist/big)."""
    small = tuple(small); big = tuple(big)
    # coefficient of Fourier series: B(d)
    Bd = np.fft.ifftn(Bk, axes=(0, 1, 2))
    # frequencies of small grid: m in 0..L-1 -> representative in -(L//2)..
    def freqs(L):
        m = np.arange(L)
        return np.where(m > L // 2, m - L, m) if L % 2 == 1 else np.where(m >= L // 2, m - L, m)
    # place coefficients on a grid indexed by integer frequency
    # evaluate at big momenta k = 2 pi (n + twist) / big
    out = np.zeros(big + (16, 16), complex)
    fs = [freqs(L) for L in small]
    ns = list(itertools.product(*[range(L) for L in small]))
    for n in itertools.product(*[range(L) for L in big]):
        acc = np.zeros((16, 16), complex)
        for m in ns:
            phase = 0.0
            for a in range(3):
                mf = fs[a][m[a]]
                phase += mf * (n[a] + twist[a]) / big[a]
            acc += Bd[m] * np.exp(2j * np.pi * phase)
        out[n] = acc
    return out
if __name__ == '__main__':
    src = np.load('../prior/pyrochlore_cubic3_n432_12.npz')['f'].astype(float)
    B = blocks(src, (3, 3, 3))
    Bk = bloch(B)
    F = assemble(Bk, (3, 3, 3))
    print('roundtrip', np.abs(F - src).max())
    # hermiticity
    print('herm', max(np.abs(Bk[n] - Bk[n].conj().T).max() for n in itertools.product(range(3), repeat=3)))
