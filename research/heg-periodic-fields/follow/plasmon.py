"""Long-wave prediction from a Gaussian density mode. Test on reserved chains."""

from common import State, bank, np, put
from run import meanerr


def basis(s):
    g = np.array(
        [
            [i, j, k]
            for i in range(-2, 3)
            for j in range(-2, 3)
            for k in range(-2, 3)
            if (i, j, k) > (0, 0, 0)
        ]
    )
    if s.d == 2:
        g = g[g[:, 2] == 0, :2]
    q = 2 * np.pi * g @ np.linalg.inv(s.L.T)
    return q[np.linalg.norm(q, axis=1) < np.linalg.norm(q, axis=1).min() + 1e-7]


def feats(x, q):
    a = np.exp(1j * x @ q.T)
    rho = a.sum(1)
    y = (np.abs(rho) ** 2).sum(1)
    g = -2 * (a * rho[:, None].conj()).imag @ q
    return np.c_[y, np.zeros(len(x)), g.reshape(len(x), -1)]


def predict(key, n, tw=0):
    x, y = bank(key)
    s = State(n, tw=tw)
    q = basis(s)
    k = np.linalg.norm(q[0])
    v = feats(x.reshape(-1, n, s.d), q)
    sf = v[:, 0].reshape(len(x), -1).mean(1) / (n * len(q))
    S = sf.mean()
    Sp = k**2 / (2 * np.sqrt(3 * s.rs if s.d == 3 else 2 * s.rs * k))
    b = 1 / (2 * n) * (1 / S - 1 / Sp)
    e = y[:, :, 4].ravel()
    F = v[:, 0]
    G = s.K * (v[:, 2:] ** 2).sum(1).mean()
    t = -np.mean(F * (e - e.mean())) / G
    return dict(
        n=n,
        k=k,
        num=len(q),
        S=meanerr(sf),
        Sp=Sp,
        gaussian=b,
        tangent=t,
        quad=G * t * t,
    )


if __name__ == "__main__":
    out = {
        key: predict(key, n, t)
        for key, n, t in [
            ("s2", 54, 0),
            ("T32", 64, 0),
            ("L10", 128, 0),
            ("L11", 128, 1),
        ]
    }
    print(out, flush=True)
    put("modes", out)
