"""The joint Newton step for cellworker.py and cellworker3.py: research/fixed-node-26/newton.py (with_error, step) for a sum over cells."""

import os
import time

import numpy as np

EFF = 0.8
TRUST = float(os.environ.get("TRUST", 0.25))  # largest change of ln psi in one step (standard deviation); a start far off needs 0.1


def curvature(O, O1, O2, l, sign, eps, W, V, moves, K, blocks=8):
    """newton.curvature of research/fixed-node-26, for any engine: the second-order energy of ln psi -> ln psi + d.O, one matrix per block of samples"""
    r1, r2 = (sign[i] * sign[0] * np.exp(l[i] - l[0]) for i in (1, 2))
    R = (O1 - O2) / (2 * eps)
    Q = (r1[:, None] * O1 - r2[:, None] * O2) / (2 * eps)
    out = []
    for i in np.array_split(np.arange(len(O)), blocks):
        w = W[i][:, None]
        zeros = K * (Q[i] * w).T @ Q[i] + (O[i] * w * V[i][:, None]).T @ O[i]
        out.append((len(i), np.where(moves[:, None] | moves, zeros, K * (R[i] * w).T @ R[i]) / len(i)))
    return out


def with_error(G, floor, cells):
    """G + floor in units d of its diagonal plus the size of its own error, from the scatter of each cell's blocks around that cell's mean"""
    M = G + floor
    d = np.sqrt(np.maximum(np.diag(M), np.diag(floor)))
    d = np.where(d > 0, d, 1.0)
    M = M / d[:, None] / d + 1e-9 * np.eye(len(d))
    l, B = np.linalg.eigh(M)
    r = np.sqrt(np.maximum(np.abs(l), 1e-8))
    T, back = B * r, B / r
    error = 0
    for A, w, blocks in cells:
        n = sum(c for c, _ in blocks)
        mean = sum(c * g for c, g in blocks) / n
        left = back.T @ (A / d).T  # modes by cell parameters
        for c, g in blocks:
            z = w * c / n * left @ (g - mean) @ left.T
            error = error + z @ z
    l2, B = np.linalg.eigh(error)
    l2, B = np.linalg.eigh(np.diag(np.sign(l)) + (B * np.sqrt(np.maximum(l2, 0))) @ B.T)
    return T @ (B * np.maximum(l2, 0.5)) @ B.T @ T.T, d


def fit(pr, pool, q, rounds, out, saver, x0, centre, show, thin, burn, draws, F0):
    m, hist, x, t0 = len(q), [], x0, time.time()
    store = [[] for _ in pr.cells]
    S = [0 for _ in pr.cells]
    for it in range(rounds):
        jobs = []
        for i, ((N, rs), A, b) in enumerate(zip(pr.cells, pr.A, pr.b)):
            j = dict(theta=A @ q + b, burn=10 * thin(N, rs) if it or x0 is not None else burn, draws=draws, thin=thin(N, rs), curve=1 if it < 3 else 4)
            if it == 0:
                j.update(dict(centre=centre) if x0 is None else dict(x=x0[i]))
            jobs.append(j)
        res = pool.run(jobs)
        if it == 0 and x0 is None:
            for i, r in enumerate(res):
                if pr.centred:
                    pr.b[i][F0] = r["theta"][F0]
                else:
                    q[pr.m + i if pr.shared else F0] = r["theta"][F0]
        for i, r in enumerate(res):
            store[i] += r["blocks"]
            S[i] = S[i] + (r["S"] - S[i]) / (it + 1)
        f = sum(w * A.T @ r["f"] for w, A, r in zip(pr.w, pr.A, res))
        noise = sum(w * w * A.T @ r["noise"] @ A for w, A, r in zip(pr.w, pr.A, res))
        hist.append((q.copy(), f, noise, sum(w * r["E"] for w, r in zip(pr.w, res)), [r["E"] for r in res], [r["se"] for r in res]))
        late = hist[max(0, min(it, int(0.4 * (it + 1)))) :]
        G = [sum(c * g for c, g in b) / sum(c for c, _ in b) for b in store]
        total = sum(w * A.T @ g @ A for w, A, g in zip(pr.w, pr.A, G))
        soft = [s * r["least"][:, None] * r["least"] for s, r in zip(S, res)]
        floor = sum(w * A.T @ s @ A for w, A, s in zip(pr.w, pr.A, soft))
        M, d = with_error(total, floor, list(zip(pr.A, pr.w, store)))
        damping = sum(w * 5e5 / N / rs**2 * A.T @ s @ A for w, A, s, (N, rs) in zip(pr.w, pr.A, S, pr.cells)) / d[:, None] / d
        for damp in np.r_[0, 0.1 * 2.0 ** np.arange(24)]:
            l, B = np.linalg.eigh(M + damp * damping)
            l = np.sqrt(np.maximum(l, 1e-9))
            U, back = B / l / d[:, None], B.T * l[:, None] * d
            a = np.mean([back @ (h[0] - q) - 0.5 * U.T @ h[1] for h in late], 0)
            var = np.einsum("ik,ij,jk->k", U, np.mean([h[2] for h in late], 0), U) / 4 / (EFF * len(late))
            keep = np.clip(1 - 1.5 * var / np.maximum(a * a, 1e-30), 0, 1)
            dq = U @ (keep * a)
            v = [A @ dq for A in pr.A]
            size = max(np.sqrt(u @ s @ u) for u, s in zip(v, S))
            if size < TRUST and all(u @ g @ u < 5e5 / N / rs**2 for u, g, (N, rs) in zip(v, G, pr.cells)):
                break
        else:  # no damping is enough: one bad block of the curvature rules the step, so shorten it
            dq, a = 0.8 * TRUST / size * dq, 0 * a
        print("round %d  weighted E %.1f  modes %d/%d  model gain %.1f  damp %.1f  move %.2f  [%.0f s]" % (it, hist[-1][3], (keep > 0).sum(), m, -(keep * (2 - keep) * a * a).sum(), damp, size, time.time() - t0))
        for c, r in zip(pr.cells, res):
            print("   " + show(c, r) + "  [%.0f + %.0f s]" % r["t"], flush=True)
        q = q + dq
        x = [r["x"] for r in res]
        if pr.centred:
            for b, r in zip(pr.b, res):
                b[F0] -= r["arg"][0]
        saver(out, q, x, hist, res)
    return q
