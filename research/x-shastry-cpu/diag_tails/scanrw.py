import numpy as np, sys
d = np.load(sys.argv[1]); TT = d["TT"].astype(float); X = d["X"]; tw0 = d["tw"].copy(); N = X.shape[1]
# bonds
import cells, pair
L,M,b,J = cells.cell(str(np.load(sys.argv[2])["name"])); b = np.array(b); J = np.array(J)
def factor(T, tw, cc):
    t, m, q, s, w, _, _, k = tw
    u = T[..., 0] - m; v = T[..., 2] - w
    a = 1 / (1 + (T[..., 1] / q)**2 + (v / k)**2)
    sp = s / (1 + 1e-10 * (T[..., 1] / q)**2)
    F = np.exp(np.minimum(300, a * (-t * u + sp * v))) * (1 + (1 - a) * (-t * u + sp * (v + u * u)))
    return F if cc == 0 else np.sign(F) * np.sqrt(F * F + cc * cc)
def eloc(tw, cc):
    G = factor(TT, tw, cc)
    h = TT[:, :-1, 3]
    ratio = np.where(h != 0, G[:, :-1] / G[:, -1:], 0)
    diag = (np.where(X[:, b[:, 0]] == X[:, b[:, 1]], 1, -1) * J / 4).sum(1)
    return diag + (h * ratio).sum(1), G[:, -1]
def hill(x, k):
    y = np.sort(np.abs(x - np.median(x)))[::-1]
    y = y[y > 0]
    return 1/np.mean(np.log(y[:k]/y[k]))
G0 = factor(TT, tw0, 0)[:, -1]
def report(name, tw, cc):
    e, G = eloc(tw, cc)
    w = (G / G0)**2; w = w / w.mean()
    ew = np.sum(w * e) / len(e) / N
    # weighted variance and hill on weighted? Hill on unweighted sample is not the target distribution.
    # resample by weights: systematic resample
    rng = np.random.default_rng(0)
    idx = rng.choice(len(e), size=len(e), p=w/w.sum())
    es = e[idx]
    k = int(np.sqrt(len(es)))
    ess = w.sum()**2 / np.sum(w**2) / len(w)
    print(f"{name:28s} E/N {ew:.6f}  hill_rw {hill(es,k):.2f}  sd/N {np.sqrt(np.sum(w*(e-ew*N)**2)/len(e))/N:.5f}  ess {ess:.2f}  max|e|/N {np.abs(e/N).max():.3f}  q999 {(np.quantile(es/N,0.999)):.4f}")
report("base c=0", tw0, 0)
for cc in (0.05, 0.1, 0.25, 0.5, 1.0, 2.0):
    report(f"smooth c={cc}", tw0, cc)
