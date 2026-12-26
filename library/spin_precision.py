"""Sensitivity to arithmetic precision on the failed #344 endpoints.

Use the 128-site checkpoint only. Recompute each neighboring determinant
from the pinned arrays. No sampler, cached inverses or state imports.
All energies are Pauli totals. This diagnostic is not a reference interval.
"""
import argparse
import json
from pathlib import Path

import numpy as np

import recheck


def inverse_det(a):
    """Partial pivoting, preserving the input dtype even for long double."""
    n = len(a)
    m = np.concatenate([a, np.eye(n, dtype=a.dtype)], axis=1)
    det = a.dtype.type(1)
    for i in range(n):
        j = i + int(np.argmax(abs(m[i:, i])))
        if i != j:
            m[[j, i]] = m[[i, j]]
            det = -det
        pivot = m[i, i]
        if not abs(pivot) > 0:
            raise ValueError("Singular component")
        det *= pivot
        m[i, i:] /= pivot
        column = m[:, i].copy()
        column[i] = 0
        m[:, i:] -= column[:, None] * m[i, i:]
    return m[:, n:], det


def component(f, K, y, reverse):
    """One term of the projected sum, before the correction factor."""
    up, down = np.flatnonzero(y > 0), np.flatnonzero(y < 0)
    if reverse:
        # Reversing both lists leaves the determinant unchanged.
        up, down = up[::-1], down[::-1]
    n = len(up)
    D = f[np.ix_(up, down)]
    B, det = inverse_det(D)
    if up.sum() % 2:
        det = -det
    fu, fd = f[np.ix_(up, up)], f[np.ix_(down, down)]
    X = fd @ B
    M = np.array([[X, D.T - X @ fu], [-B, B @ fu]])
    P = M[0, 0]*M[1, 1] - M[0, 1]*M[1, 0]
    kk, kd, ku = K[np.ix_(down, up)], K[np.ix_(down, down)], K[np.ix_(up, up)]
    g = -kk/2
    h = g*P
    field = K @ y
    E = h.sum() + (y @ field) / 8
    R = (h*h).sum()
    # Trace of Y^2 with Y[b,p,c,i] = sum over a,q of C[a,b,q,p] M[a,c,q,i].
    C = g*np.array([[M[1, 1], -M[1, 0]], [-M[0, 1], M[0, 0]]])
    Y = C.transpose(1, 3, 0, 2).reshape(2*n, 2*n) @ M.transpose(0, 2, 1, 3).reshape(2*n, 2*n)
    Z = g.T @ P
    diag = (field[down][:, None] - field[up][None, :] - 2*kk) / 2
    W = (Z*Z.T).sum() - (Y*Y.T).sum() + (g*(P*diag + (kd@P + P@ku - kk)/2)).sum()
    return det, E, R, W, np.linalg.norm(D, np.inf)*np.linalg.norm(B, np.inf)


def amplitude(p, x, reverse):
    phi, E, R, W, cond = np.array([
        component(p["f"], p["K"], x[g], reverse) for g in p["G"]
    ]).T
    psi = phi.sum()
    e = (phi*E).sum()/psi
    r = ((phi**2)*R).sum()/(phi**2).sum() * (abs(phi).sum()/psi)**2
    v = (phi*(W + E**2)).sum()/psi - e**2 - p["w"]
    u = e - p["m"]
    a = 1/(1 + (r/p["q"])**2 + (v/p["k"])**2)
    s = p["s"]/(1 + 1e-10*(r/p["q"])**2)
    G = -p["t"]*u + s*v
    F = 1 + (1-a)*(G + s*u**2)
    return psi*np.exp(min(300, a*G))*F, cond.max(), abs(phi).sum()/abs(psi)


def value(p, x, reverse):
    K = p["K"]
    v, worst, ratio = amplitude(p, x, reverse)
    diag = x @ K @ x / 2
    neighbors = []
    for i, j in zip(*np.nonzero(np.triu(K, 1))):
        if x[i] == x[j]:
            continue
        y = x.copy()
        y[i], y[j] = x[j], x[i]
        q, cond, cancellation = amplitude(p, y, reverse)
        neighbors.append(2*K[i, j]*q/v)
        worst, ratio = max(worst, cond), max(ratio, cancellation)
    total = diag + np.sum(neighbors)
    if not np.isfinite([v, total, worst, ratio]).all():
        raise ValueError("Invalid amplitude or energy")
    return dict(mantissa_bits=np.finfo(K.dtype).nmant+1, reverse=reverse,
                n_neighbors=len(neighbors), total=float(total),
                worst_condition_inf=float(worst), largest_projection_ratio=float(ratio))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path.home()/".cache"/"qmbl-rechecks")
    args = parser.parse_args()
    if np.finfo(np.longdouble).nmant <= np.finfo(np.float64).nmant:
        parser.error("This diagnostic requires extended precision long double")
    row = recheck.checkpoint(344)
    folder = args.cache/"344"/row["weights_sha256"]
    recheck.inputs(row, folder)
    doc = json.loads((recheck.Q04.parent/"344-failed.json").read_text())
    if doc["plan"]["plans"][0]["checkpoint"] != row["weights_sha256"] or doc["passed"] is not False:
        raise ValueError("Unexpected failed profile")
    with np.load(folder/"params.npz", allow_pickle=False) as z:
        original = dict(z)
    if not np.array_equal(original["f"], original["f"].T):
        raise ValueError("Need a symmetric pair matrix")
    results = []
    for bad in doc["outside"]:
        x = np.array(bad["spins"], dtype=np.int32)
        if x.shape != (128,) or x.sum() or not np.isin(x, (-1, 1)).all():
            raise ValueError("Expected the zero-magnetization sector")
        values = []
        for dtype in (np.float64, np.longdouble):
            p = {k: a.astype(dtype) if k != "G" else a for k, a in original.items()}
            for reverse in (False, True):
                values.append(value(p, x, reverse))
        results.append(dict(chain=bad["chain"], draw=bad["draw"], values=values))
    print(json.dumps(dict(diagnostic_only=True, claim_ready=False, pr=344,
                          checkpoint=row["weights_sha256"], results=results), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
