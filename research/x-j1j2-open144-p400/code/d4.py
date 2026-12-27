import numpy as np
def classes_d4(L, M, transpose=True):
    """open square: pairs related by reflections in the two axes and inversion (and i <-> j) share a parameter."""
    N = L*M; I = np.arange(N); x, y = I//M, I % M
    maps = [x*M + y, (L-1-x)*M + y, x*M + (M-1-y), (L-1-x)*M + (M-1-y)]
    codes = []
    for p in maps:
        codes.append(p[:, None]*N + p[None])
        if transpose: codes.append(p[None]*N + p[:, None])
    code = np.stack(codes).min(0)
    u, c = np.unique(code, return_inverse=True)
    return c.reshape(N, N).astype(np.int32), np.ones((N, N))
