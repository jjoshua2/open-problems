import numpy as np, cells
def coords(L):
    return np.array([(i // L, i % L) for i in range(L*L)])
def transfer(f_src, Ls, Lt, mode="nearest"):
    cs, ct = coords(Ls), coords(Lt)
    out = np.zeros((Lt*Lt, Lt*Lt))
    for a in range(Lt*Lt):
        for b in range(Lt*Lt):
            # displacement with sublattice of a
            d = ct[b] - ct[a]
            # wrap to [-L/2, L/2)
            d = (d + Lt//2) % Lt - Lt//2
            sub = tuple(ct[a] % 2)
            best = None
            for i in range(Ls*Ls):
                if tuple(cs[i] % 2) != sub: continue
                dd = cs - cs[i]
                dd = (dd + Ls//2) % Ls - Ls//2
                dist = np.abs(dd - d).sum(1)
                j = np.argmin(dist)
                if best is None or dist[j] < best[0]:
                    best = (dist[j], f_src[i, j])
            out[a, b] = best[1]
    return out
if __name__ == "__main__":
    src = np.load("ss16_v1.npz")["f"]; tgt = np.load("fit_ss10_s1.npz")["f"]
    t = transfer(src, 16, 10)
    np.savez("ss10_from16.npz", f=t, name="ss-10x10-0.8")
    print("corr", np.corrcoef(t.ravel(), tgt.ravel())[0,1])
