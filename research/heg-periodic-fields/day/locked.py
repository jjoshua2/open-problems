"""Spin-normalized winding control on a new purely spatial determinant."""

import ast
import ctypes as ct
import json
import sys
import time
from pathlib import Path
from types import SimpleNamespace

from plane import Plane, bank, data, np, out
from scipy.special import gammaln, roots_jacobi


def load_functions(unit):
    # Load the tracked definitions without importing the old bank driver
    # and its unrelated native libraries.
    fn = ct.CDLL("./work/day/angle.so").angles
    I, V = ct.c_int, ct.c_void_p
    fn.argtypes = [I, I, V, V, I, V, V, V]
    fn.restype = None
    deep = SimpleNamespace()
    env = dict(
        np=np,
        fnA=fn,
        roots_jacobi=roots_jacobi,
        gammaln=gammaln,
        deep=deep,
        fc=SimpleNamespace(a=unit),
    )
    for path, name in [
        ("spinsector/train", "angles"),
        ("spinsector/singlet", "angular"),
        ("winding/lock", "basis"),
        ("winding/jointlock", "one"),
        ("winding/double", "spin"),
    ]:
        (f,) = [
            n
            for n in ast.parse(Path(path + ".py").read_text()).body
            if isinstance(n, ast.FunctionDef) and n.name == name
        ]
        exec(compile(ast.Module([f], type_ignores=[]), path, "exec"), env)
    deep.angular = env["angular"]
    return env["one"], env["spin"]


def trial(key, count=64):
    info = data(key)
    n = info["n"]
    assert info["spin"] in ("polar", "gasP") and info["valid"]
    if info["spin"] == "gasP":
        from gas import Gas

        s = Gas(n, info["tw"], "gasP", info["fit"], rs=info["rs"])
        np.testing.assert_array_equal(s.site, info["occupied"])
    else:
        s = Plane(n, info["tw"], "polar", info["fit"], rs=info["rs"])
    np.testing.assert_array_equal(s.p, info["p"])
    model, spin = load_functions(s.unit)
    x, y = bank("day/" + key)
    p = np.array(json.loads(Path("winding/data/train1.json").read_text())["p"])
    q = 2 * np.pi * np.linalg.inv(s.L.T)[1]
    assert np.allclose(s.L @ q, [0, 2 * np.pi])
    start = time.monotonic()

    def calc(v, exact=False):
        a, J = model(v, s.L, q, p)
        return spin(v, q, a, J, exact)

    # Test normalization, sign transport under wraps and the SU(2) rule.
    z = x[:4, 0].reshape(4, -1)
    a, b = calc(z, True)
    d, e = calc(z)
    diff = np.r_[abs(a - d).max() / a[:, 0].mean(), abs(b - e).max()]
    assert max(diff) < 1e-5, diff
    w = z.copy()
    w[:, :2] += s.L[1]
    ang, g = model(w, s.L, q, p)
    orig, f = model(z, s.L, q, p)
    ang[:, 0] -= 2 * np.pi
    assert abs(ang - orig).max() < 1.0e-7
    assert abs(g - f).max() < 1.0e-7
    # A wrapped spinor changes sign, toggling the second half twist.
    take = np.linspace(0, x.shape[1], count, endpoint=False, dtype=int)
    idx = x[:, take].reshape(-1, n * 2)
    values = []
    norm = []
    for j in range(0, len(idx), 12):
        a, b = calc(idx[j : j + 12])
        assert a[:, 0].min() > 0 and abs(a[:, 3] / a[:, 0]).max() < 1.0e-5
        values.append(s.K * (a[:, 1] / a[:, 0] - 0.25 * (b * b).sum(1)))
        norm.append(a[:, 0])
    values = np.concatenate(values).reshape(len(x), -1)
    assert values.min() > -1.0e-7

    def ratio(u, v):
        a = (u * v).sum(1)
        b = v.sum(1)
        return np.r_[a.sum(), a.sum() - a] / np.r_[b.sum(), b.sum() - b]

    def est(a):
        return [a[0], a[1:].std() * np.sqrt(len(x) - 1)]

    E = ratio(y[:, :, 1], y[:, :, 0])
    cost = ratio(values, y[:, take, 0])
    item = dict(
        source=key,
        initial=[1, info["tw"]],
        final=[1, 1 - info["tw"]],
        parent=est(E),
        cost=est(cost),
        costDeleted=cost[1:],
        rs=s.rs,
        energy=est(E + cost),
        angularCheck=diff,
        measurements=values.size,
        minNorm=np.min(np.concatenate(norm)),
        seconds=time.monotonic() - start,
    )
    out("locked_" + key, item)
    print(key, item, flush=True)


if __name__ == "__main__":
    for key in sys.argv[1:]:
        trial(key)
