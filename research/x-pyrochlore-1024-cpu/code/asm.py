import numpy as np, itertools
def assemble_real(B, ext):
    ext = tuple(ext); nb = 16
    cs = list(itertools.product(*map(range, ext)))
    ix = {c: k for k, c in enumerate(cs)}
    N = len(cs) * nb
    F = np.zeros((N, N))
    for a, ca in enumerate(cs):
        for b, cb in enumerate(cs):
            d = tuple((cb[k] - ca[k]) % ext[k] for k in range(3))
            F[a*nb:(a+1)*nb, b*nb:(b+1)*nb] = B[d]
    return (F + F.T) / 2
