"""Lanczos Ritz estimators for sampled Krylov rows.
Identity used: mu2 = <e^2>, mu3 = <e b2>, mu4 = <b2^2>, mu5 = <b2 b3> in expectation, but also
mu4 = <e b3> and mu3 = <b3> in expectation. Lower-variance choices are picked below."""
import numpy as np

def moments(R, variant="low"):
    e, b2, b3 = R[:, 0], R[:, 1], R[:, 2]
    mu = np.zeros(6); mu[0] = 1.0; mu[1] = e.mean()
    if variant == "low":
        mu[2] = (e * e).mean(); mu[3] = (e * b2).mean(); mu[4] = (b2 * b2).mean(); mu[5] = (b2 * b3).mean()
    elif variant == "b":
        mu[2] = b2.mean(); mu[3] = b3.mean(); mu[4] = (e * b3).mean(); mu[5] = (b2 * b3).mean()
    elif variant == "avg":
        mu[2] = 0.5 * ((e * e).mean() + b2.mean()); mu[3] = 0.5 * ((e * b2).mean() + b3.mean())
        mu[4] = 0.5 * ((b2 * b2).mean() + (e * b3).mean()); mu[5] = (b2 * b3).mean()
    return mu

def ritz_all(mu, p, cutoff=1e-10):
    k = p + 1
    S = np.array([[mu[a + b] for b in range(k)] for a in range(k)])
    Hm = np.array([[mu[a + b + 1] for b in range(k)] for a in range(k)])
    # centre the Krylov vectors: column a of T maps monomials to H^a psi - projection
    T = np.eye(k)
    for a in range(1, k):
        T[0, a] = -mu[a]
    if k == 3:
        # orthogonalise H^2 psi against centred H psi using exact moments
        v1 = mu[2] - mu[1] ** 2
        c12 = mu[3] - mu[1] * mu[2]
        T[1, 2] = -c12 / v1 if v1 > 0 else 0.0
        T[0, 2] = -mu[2] - T[1, 2] * (-mu[1])
    S2 = T.T @ S @ T; H2 = T.T @ Hm @ T
    d = np.sqrt(np.abs(np.diag(S2))); d[d == 0] = 1
    S2 = S2 / np.outer(d, d); H2 = H2 / np.outer(d, d)
    w, V = np.linalg.eigh(S2)
    keep = w > cutoff * w.max()
    Q = V[:, keep] / np.sqrt(w[keep])
    ev, vec = np.linalg.eigh(Q.T @ H2 @ Q)
    out = []
    for r in range(len(ev)):
        cn = Q @ vec[:, r]
        c = T @ (cn / d)
        nrm = c @ S @ c
        ov = (S @ c)[0] / np.sqrt(nrm) if nrm > 0 else 0.0
        out.append((float(ev[r]), float(ov ** 2)))
    return out, w / w.max()

def pick(R, p, variant="low", wmin=0.5):
    rr, sw = ritz_all(moments(R, variant), p)
    # physical root: lowest Ritz value among roots carrying most of the host weight; fallback max-weight root
    cands = [t for t in rr if t[1] >= wmin]
    if cands:
        return min(cands)[0]
    return max(rr, key=lambda t: t[1])[0]
