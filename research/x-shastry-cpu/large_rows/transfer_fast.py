import numpy as np
def transfer(f_src, Ls, Lt):
    """Copy pair function by sublattice of the first site and wrapped displacement (nearest source displacement)."""
    cs = np.array([(i // Ls, i % Ls) for i in range(Ls * Ls)]); ct = np.array([(i // Lt, i % Lt) for i in range(Lt * Lt)])
    out = np.zeros((Lt * Lt, Lt * Lt))
    def wrap(d, L): return (d + L // 2) % L - L // 2
    for a in range(Lt * Lt):
        sub = tuple(ct[a] % 2)
        d = wrap(ct - ct[a], Lt)
        cand = np.nonzero((cs[:, 0] % 2 == sub[0]) & (cs[:, 1] % 2 == sub[1]))[0]
        # source displacements from each candidate; choose candidate with displacement closest to d, use its partner
        best = np.full(Lt * Lt, np.inf); val = np.zeros(Lt * Lt)
        for i in cand:
            dd = wrap(cs - cs[i], Ls)
            dist = np.abs(dd[None, :, :] - d[:, None, :]).sum(-1)  # (Lt^2, Ls^2)
            j = dist.argmin(1); dm = dist.min(1)
            upd = dm < best; best[upd] = dm[upd]; val[upd] = f_src[i, j[upd]]
        out[a] = val
    return out
