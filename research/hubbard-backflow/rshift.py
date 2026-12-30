"""Energy of a sum over stripe positions, on samples of the parent: rshift.py state out [samples per chain] [sweeps between] [burn] [seed]. No new parameters.
Psi = sum_d w_d T^d psi, T the shift by one site along y. (T^d psi)(x) = s_d(x) psi(T^-d x) with s_d the sign of reordering the electrons, and its local energy at x is that of psi at T^-d x.
So <psi|T^d psi> and <psi|H T^d psi> are means of r_d and r_d e_d over |psi|^2, r_d = s_d psi(T^-d x) / psi(x). Double precision; errors from the chains (jackknife). Resumable."""
import sys, os, time, numpy as np, cbf, rbf, hubbf as H
def sign(q, ly, d):
    """sign of sorting the sites again after the shift y -> y - d, both spins; q: 0 empty, 1 up, 2 down, 3 both (one species at a time, so the up/down order doesn't matter)"""
    n, L = q.shape; y = np.arange(L) % ly; new = np.arange(L) - y + (y - d) % ly; s = np.ones(n)
    for b in (1, 2):
        o = (q & b) > 0
        for x0 in range(0, L, ly):                                      # only electrons of one column change places
            wrap = o[:, x0:x0 + ly][:, (np.arange(ly) - d) != (np.arange(ly) - d) % ly].sum(1); s *= np.where(wrap * (o[:, x0:x0 + ly].sum(1) - wrap) % 2, -1.0, 1.0)
    return s
def shift(q, ly, d): return np.ascontiguousarray(np.roll(q.reshape(len(q), -1, ly), -d, 2).reshape(len(q), -1))
def value(R, c, c0, q, cls):
    l, sg = np.zeros(len(q)), np.zeros(len(q))
    for k in range(0, len(q), 1024): _, _, _, l1, _ = rbf.grad(R, c, c0, q[k:k + 1024], cls, np.zeros(R.P, np.int32), 1); l[k:k + 1024], sg[k:k + 1024] = l1, R.sg
    return l, sg
def eloc(R, c, c0, q): return R.run(c, c0, q.copy(), H.seeds(len(q), 1), ns=1, thin=0)[1][0]
if __name__ == "__main__":
    st, R, c, c0, d = rbf.load(sys.argv[1]); out = sys.argv[2]; a = [int(v) for v in sys.argv[3:]] + [64, 3, 90, 41][len(sys.argv) - 3:]; ns, thin, burn, seed = a; g = st.geo; L, ly = g.L, g.ly; nc = 128; cls = cbf.classes(g, freeze=("O", "J")); f = out + ".npz"; block = 8
    if os.path.exists(f): z = dict(np.load(f)); x, r = z["x"], z["rng"]; Q = [z[k] for k in ("l", "s", "e")]; done = len(Q[0]) // nc
    else: r = H.seeds(nc, seed); x = d["x"][np.arange(nc) % len(d["x"])].copy(); R.run(c, c0, x, r, burn=burn, ns=0, eloc=False); Q = [np.zeros((0, 5)) for _ in range(3)]; done = 0
    D = (0, 1, -1, 2, -2); t0 = time.time()
    while done < ns:
        q = R.run(c, c0, x, r, ns=block, thin=thin, eloc=False)[0].reshape(-1, L); W = [[], [], []]
        for k in D: y = shift(q, ly, k); l, s = value(R, c, c0, y, cls); W[0].append(l); W[1].append(s * sign(q, ly, k)); W[2].append(eloc(R, c, c0, y))
        Q = [np.concatenate([A, np.stack(B, 1)]) for A, B in zip(Q, W)]; done += block; np.savez(f + ".tmp.npz", x=x, rng=r, l=Q[0], s=Q[1], e=Q[2]); os.replace(f + ".tmp.npz", f); print(done * nc, round(time.time() - t0), flush=True)
    l, s, e = Q; ch = np.arange(len(l)) % nc; rr = s * s[:, :1] * np.exp(l - l[:, :1]); bad = ~np.isfinite(rr * e).all(1); print("not finite", bad.sum()); rr[bad] = 0; e = np.where(np.isfinite(e), e, 0)
    A = np.stack([rr[:, 0] * e[:, 0]] + [(rr[:, 2 * k - 1] * e[:, 2 * k - 1] + rr[:, 2 * k] * e[:, 2 * k]) / 2 for k in (1, 2)] + [(rr[:, 2 * k - 1] + rr[:, 2 * k]) / 2 for k in (1, 2)], 1); C = np.stack([A[ch == k].mean(0) for k in range(nc)])
    jk = (C.sum(0) - C) / (nc - 1); err = lambda v: np.sqrt((nc - 1) * v.var()); en = lambda m, u: (m[..., 0] * u[0] + m[..., 1] * u[1] + m[..., 2] * u[2]) / (u[0] + m[..., 3] * u[1] + m[..., 4] * u[2]); q2 = 2 ** .5
    print("overlaps", [f"{C[:, k].mean():.4f} +- {err(jk[:, k]):.4f}" for k in (3, 4)], "chain spread of r1", rr[:, 1].std(), "largest", abs(rr[:, 1:]).max())
    for n, u in (("parent", (1, 0, 0)), ("two, +", (2, 2, 0)), ("two, -", (2, -2, 0)), ("three 1 sqrt2 1, +", (4, 4 * q2, 2)), ("three 1 -sqrt2 1", (4, -4 * q2, 2)), ("three equal, +", (3, 4, 2)), ("three equal, -", (3, -4, 2))):
        v, p = en(jk, u) / L, jk[:, 0] / L; m = C.mean(0); print(f"{n:20s} E {en(m, u) / L:.6f} +- {err(v):.6f}   minus parent {en(m, u) / L - m[0] / L:+.6f} +- {err(v - p):.6f}", flush=True)
