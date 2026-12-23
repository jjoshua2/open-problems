"""Cross-check density sum, complete projected kinetic traces and signs."""

from check import check, cusp
from common import BCC, bank, np, put


def tests():
    X = bank("s2")[0][::4, ::120].reshape(-1, 54, 3)
    s = BCC("charge")
    F = s.fields
    raw = F.ev(X)
    total = F.ev(X, s.w)
    rho = np.exp(1j * X @ F.q.T).sum(1)
    ref = np.zeros((len(X), len(s.w)))
    for j, a, b, c in F.terms:
        ref[:, j] += (rho[:, a] * rho[:, b] * (1 if c < 0 else rho[:, c])).real
    err = abs((ref - raw[:, :, 0]) @ s.w).max()
    match = abs(np.einsum("k,bki->bi", s.w, raw) - total).max()
    shift = abs(F.ev(X + [0.37, -0.11, 0.21], s.w) - total).max()
    out = dict(independent=err, contract=match, shift=shift)
    assert max(out.values()) < 1e-8
    for name, u in [
        ("charge", s),
        ("chargeShort", BCC("charge", True)),
        ("refine", BCC("refine")),
    ]:
        a = check(u)
        a["cusp"] = cusp(u)
        assert max(a["raiseError"], a["sym"]) < 1e-8
        assert a["trace"] < 0.003 and a["energy"] < 0.005 and a["grad"] < 1e-6
        if name == "chargeShort":
            assert abs(a["cusp"]["residual"]).max() < 0.001
        out[name] = a
    put("checks", out)
    print(out)


if __name__ == "__main__":
    tests()
