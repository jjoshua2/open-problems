"""Research-only local audit of real polarized triangular fluid and crystal states."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np
import torch as th

import oracle as ref  # grid/oracle.py, the CPU-only evaluator from X-heg-cap-grid

assert Path(ref.__file__).resolve() == Path("grid/oracle.py").resolve()
tensor = ref.tensor
DAY = Path("day/data")
OUT = Path("motion/data")
LIMIT = dict(
    sign=0, log=1.e-7, gradient=1.e-7, scaledTrace=1.e-5, kinetic=1.e-5,
    potential=1.e-5, split=1.e-6, energy=2.e-5, balance=2.e-5, weight=1.e-7,
)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def sites(primitive, L):
    # Integer representatives in the half-open simulation parallelogram.
    # Classify by integer adjugate rather than rounding a floating-point inverse.
    sub = np.rint(L @ np.linalg.inv(primitive)).astype(int)
    (a, b), (c, d) = sub
    det = a*d - b*c
    candidates = ref.grid(int(np.abs(sub).sum(0).max()))
    numer = candidates @ np.array([[d, -b], [-c, a]])
    keep = ((numer >= 0) & (numer < det)).all(1)
    pts = candidates[keep]
    # Column convention of release/run.py. The order matters for the sign.
    order = np.lexsort((pts[:, 1], pts[:, 0], pts[:, 0] % 2))
    assert len(order) == det
    return pts[order] @ primitive


class Cross(ref.Cap):
    """Inherit independent bond, dipole, quadrupole and polynomial flow algebra."""

    def __init__(self, info):
        self.name = info["fit"]
        model = ref.read(self.name)
        self.n = n = model["n"]
        self.rs = model["rs"]
        self.tw = tw = info["tw"]
        self.fluid = model["spin"] == "gasP"
        self.K = 5e5 / (n * self.rs**2)
        assert n in (64, 128) and 30 <= self.rs <= 33 and tw in (0, 1)
        assert all(model[k] == info[k] for k in ("n", "rs", "spin"))
        assert model["spin"] in ("polar", "gasP") and info["valid"]
        assert "elastic" not in model and "pattern" not in model
        p = np.array(model["params"], dtype=float)
        assert p.shape == (105,) and p[99] == n and p[104] == 1
        assert p[40] == p[41] == 1 and 0 < p[100] <= 6
        assert np.array_equal(p[73:81], p[81:89])
        for start, end in [(24, 29), (32, 39), (47, 52), (55, 62), (65, 72), (102, 104)]:
            assert not p[start:end].any()
        p[101] = tw
        np.testing.assert_array_equal(p, info["p"])
        self.p = tensor(p)
        primitive, L = ref.cell(n)
        self.primitive, self.L = primitive, tensor(L)
        self.inv = tensor(np.linalg.inv(L))
        self.images = tensor(ref.grid(1) @ L)
        B = 2 * np.pi * np.linalg.inv(L).T
        self.i, self.j = th.triu_indices(n, n, 1, device="cpu")
        self.radii = tensor([0.85, 1.2, 1.6, 2.15, 2.65, 3.04, 4.1, 5.5, 7.58])
        self.density = ref.Density(primitive, B, model)
        if self.fluid:
            assert p[0] == 0 and info["up"] == n
            self.inner = n / 64
            self.cap = model["ceiling"]
            self.width = model["inverseWidth"]
            assert (self.cap, self.width) == (-7.5 * n / 128, 256 / n)
            self.k = tensor(ref.occupied(B, tw, n))
            np.testing.assert_allclose(self.k.numpy(), info["occupied"], atol=1e-13, rtol=0)
        else:
            assert p[0] > 0 and "ceiling" not in model
            # The uncapped crystal uses the original scale even at N=64.
            self.inner = 2.
            self.site = tensor(sites(primitive, L))
            self.rc2 = 9.4**2 if n == 128 else np.pi*n/(2*np.sqrt(3))
            # At most one image lies strictly inside the cutoff.
            nonzero = ref.grid(3)
            shortest = np.linalg.norm(nonzero[nonzero.any(1)] @ L, axis=1).min()
            assert 4*self.rc2 <= shortest**2 + 1.e-10
            self.shifts = tensor(ref.grid(1))
            self.bits = tensor([1, tw])

    def orbitals(self, y):
        if self.fluid:
            phase = y @ self.k.T
            return th.stack((phase.cos(), phase.sin()), dim=2).reshape(self.n, self.n)
        delta = y[:, None] - self.site
        # Image selection is discrete. Check all nine candidates, then build
        # the selected term in the AD graph, with derivatives through y.
        with th.no_grad():
            base = th.round(delta @ self.inv)
            local = delta - base @ self.L
            r2 = (local[:, :, None] - self.images).square().sum(-1)
            assert ((r2 < self.rc2).sum(-1) <= 1).all()
            image = base + self.shifts[r2.argmin(-1)]
            parity = 1 - 2 * ((image @ self.bits) % 2)
        r2 = (delta - image @ self.L).square().sum(-1)
        u = ((1 - r2/self.rc2)/0.36).clamp(0, 1)
        taper = u**3 * (10 - 15*u + 6*u**2)
        return parity * th.exp(-0.5*self.p[0]*r2) * taper

    def logabs(self, x):
        # Adapt grid/oracle.py to the actual rs, and allow the original
        # uncapped crystal gate as well as the capped homogeneous fluid.
        r = self.bonds(x, 7.58)[3].sqrt()
        z = r[:, None] / self.radii
        pair = ((1-z).clamp_min(0)**4 * (1+4*z)).sum(0) @ (self.p[1:10] + self.p[10:19])
        cusp = -self.rs * (1.3/18) * (1-r/1.3).clamp_min(0).pow(6).sum()
        first, raw = self.gates(x)
        second = raw
        if self.fluid:
            arg = self.width * (raw - self.cap)
            second = raw - th.logaddexp(raw.new_zeros(()), arg) / self.width
        y, mixed = self.mix(x)
        sign, logdet = th.linalg.slogdet(self.orbitals(y))
        return sign, logdet + pair + cusp + first + second + mixed + self.density(x), raw


def point(state, native, x):
    # ref.evaluate uses the supplied kinetic prefactor but the original
    # oracle's Ewald output is normalized to ref.RS, so rescale only V.
    obs, grad = ref.evaluate(state, x)
    obs["potential"] *= ref.RS/state.rs
    obs["energy"] = obs["potential"] + obs["kinetic"]
    potential2 = ref.ewald(x, 4.35) * ref.RS/state.rs
    z = native.ev(x, 2)[0]
    kin = float(native.kinetic(z[None])[0])
    errs = dict(
        sign=abs(obs["sign"] - z[1]),
        log=abs(obs["log"] - z[0]),
        gradient=np.max(abs(grad - z[5:])),
        scaledTrace=state.K * abs(obs["logTrace"] - z[2]),
        kinetic=abs(obs["kinetic"] - kin),
        potential=abs(obs["potential"] - z[4]),
        split=abs(obs["potential"] - potential2),
        energy=abs(obs["energy"] - (kin + z[4])),
        balance=abs(obs["balance"] - (kin - state.K*(z[5:] @ z[5:]))),
    )
    assert obs["sign"] and np.isfinite(grad).all()
    return obs, grad, errs


def symmetry(state, native, x, obs, grad):
    # Both primitive translations must preserve the signed determinant for
    # the one-primitive-cell crystal projection. Test signed wraps separately.
    n = state.n
    ref_grad = grad.reshape(n, 2)
    cases = []
    for j in range(2):
        wrapped = x.copy()
        wrapped[j] += state.L[j].numpy()
        cases.append(("wrap" + str(j), wrapped, -1 if j == 0 or state.tw else 1, ref_grad))
        cases.append(("primitive" + str(j), x + state.primitive[j], 1, ref_grad))
    if state.fluid:
        cases.append(("continuous", x + [0.119, -0.347], 1, ref_grad))
    order = np.arange(n)
    order[0], order[-1] = n - 1, 0
    cases.append(("exchange", x[order], -1, ref_grad[order]))
    vals = native.ev(np.stack([item[1] for item in cases]))
    result = {}
    for (label, pos, phase, target), v in zip(cases, vals):
        a = tensor(pos).clone().requires_grad_(True)
        sign, log, _ = state.logabs(a)
        (g,) = th.autograd.grad(log, a)
        expected = phase * obs["sign"]
        result[label] = dict(
            sign=max(abs(sign.item()-expected), abs(v[1]-expected)),
            log=max(abs(log.item()-obs["log"]), abs(v[0]-obs["log"])),
            gradient=max(np.max(abs(g.numpy()-target)), np.max(abs(v[5:]-target.ravel()))),
        )
    return result


def shift(state, info, index, bounded):
    # Reproduce column order and vectorized random draws, then use a fully
    # normalized wrapped Gaussian with nine copies on each axis.
    size = info["chainCount"] * info["count"]
    flat = index[0] * info["count"] + index[1]
    seed = info["seed"] + (7100000 if bounded else 5000000)
    rng = np.random.Generator(np.random.Philox(seed))
    sigma = np.sqrt(2 / (state.n * float(state.p[0])))
    unit = state.primitive
    if bounded:
        anchors = rng.choice([0, -1, 1], size=size, p=[.65, .175, .175])
        uniform = anchors != 0
    disp = rng.standard_normal((size, 2)) * sigma @ np.linalg.inv(unit)
    disp -= np.rint(disp)
    if not bounded:
        uniform = rng.random(size) < 0.03
    disp[uniform] = rng.uniform(-0.5, 0.5, (uniform.sum(), 2))
    if not bounded:
        anchors = rng.choice([-1, 0, 1], size=size, p=[.04, .92, .04])
    h = disp[flat] @ unit
    area = np.linalg.det(unit)
    Z = 2 * np.pi * sigma**2 / area
    dist = np.linalg.norm(h + ref.grid(4) @ unit, axis=1)
    gaussian = np.exp(-0.5 * (dist / sigma)**2).sum() / Z
    if bounded:
        masses = np.array([.175, .65 * gaussian, .175])
    else:
        # sample2.project stores the weight divided by the shift-independent
        # Gaussian normalization Z. Keep that convention in the bank check.
        masses = np.array([.04, .92, .04]) * Z * (.97 * gaussian + .03)
    return seed, h, int(anchors[flat]), masses


def projection(state, native, info, index, x, row, pin, bounded):
    seed, h, anchor, masses = shift(state, info, index, bounded)
    assert (masses > 0).all()
    values = [None] * 3
    values[anchor + 1] = pin[:2]
    errors = {}
    for i in (-1, 0, 1):
        if i == anchor:
            continue
        a = x + ((i - anchor) * 0.5) * h
        if i == 0:
            sign, log, _ = state.logabs(tensor(a))
            values[1] = (dict(log=log.item(), sign=int(sign.item())), None)
            z = native.ev(a)[0]
            errors["center"] = dict(log=abs(log.item() - z[0]), sign=abs(sign.item() - z[1]))
        else:
            obs, grad, err = point(state, native, a)
            errors["left" if i < 0 else "right"] = err
            values[i+1] = obs, grad
    (left, gl), _, (right, gr) = values
    # Form a ratio of scaled signed amplitudes. The common normalization and
    # common density factor then cancel without assuming translation invariance.
    logs = np.array([v[0]["log"] for v in values])
    amplitudes = np.array([v[0]["sign"] for v in values]) * np.exp(logs - logs.max())
    weight = amplitudes[0] * amplitudes[2] / (masses @ amplitudes**2)
    if bounded:
        assert abs(weight) <= 1 / .35 + 1e-10
    T = 0.5 * (left["kinetic"] + right["kinetic"])
    E = 0.5 * (left["energy"] + right["energy"])
    balance = T - state.K * (gl @ gr)
    errors["projectedRow"] = dict(
        weight=abs(weight - row[0]) / max(1., abs(row[0])),
        kinetic=abs(T-row[2]), energy=abs(E-row[1]), balance=abs(balance-row[3]),
        potential=abs(left["potential"] - right["potential"]),
    )
    report = dict(seed=seed, anchor=anchor, h=h.tolist(),
                  signs=[v[0]["sign"] for v in values], weight=weight, energy=E,
                  kinetic=T, balance=balance)
    return report, errors


def case(key, tw, banks, bounded):
    from joint2 import trial

    start = time.monotonic()
    info = ref.read(key)
    assert info["tw"] == tw
    state = Cross(info)
    native = trial(info, state.name)
    assert native.K == state.K or abs(native.K-state.K) < 1e-12
    np.testing.assert_array_equal(native.p, info["p"])
    np.testing.assert_allclose(native.L, state.L.numpy(), rtol=0, atol=1e-12)
    expected = state.k if state.fluid else state.site
    np.testing.assert_allclose(native.site, expected.numpy(), rtol=0, atol=1e-12)
    model_hash = digest(DAY / (state.name + ".json"))
    manifest = OUT / (key + ".json")
    if manifest.exists():
        record = json.loads(manifest.read_text())
        assert record["status"] == "complete" and record["cfg"]["sha"] == model_hash
        for k in ("fit", "tw", "n", "rs", "seed", "count"):
            assert record["cfg"][k] == info[k]

    shape = info["chainCount"], info["count"]
    idx = min(3, shape[0]-1), shape[1]//2
    with np.load(banks / (key + ".npz"), allow_pickle=False) as bank:
        positions, rows = bank["x"], bank["rows"]
        assert positions.dtype == rows.dtype == np.float64
        assert positions.shape == shape + (state.n, 2) and rows.shape == shape + (8,)
        x, row = positions[idx].copy(), rows[idx].copy()
        del positions, rows
    pin = point(state, native, x)
    obs, grad, err = pin
    errors = dict(pinned=err, saved=dict(
        energy=abs(row[4] - obs["energy"]), balance=abs(row[5] - obs["balance"]),
        potential=abs(row[1] - row[2] - obs["potential"]),
    ))
    errors.update(symmetry(state, native, x, obs, grad))
    projected = {}
    if state.fluid:
        assert not bounded and row[0] == 1 and row[1] == row[4] and row[3] == row[5]
        errors["saved"]["kinetic"] = abs(row[2] - obs["kinetic"])
    else:
        for use_bound in ([False, True] if bounded else [False]):
            label = "bounded" if use_bound else "standard"
            target = row
            if use_bound:
                with np.load(Path("work/grid") / ("shift" + key + ".npz"), allow_pickle=False) as f:
                    y = f["rows"]
                    assert y.shape == shape + (8,) and y.dtype == np.float64
                    target = y[idx].copy()
                    del y
                np.testing.assert_array_equal(target[4:], row[4:])
            projected[label], discrepancies = projection(
                state, native, info, idx, x, target, pin, use_bound
            )
            errors.update({label + "." + k: v for k, v in discrepancies.items()})

    failures = [f"{group}.{k}" for group, checks in errors.items()
                for k, v in checks.items() if not v <= LIMIT[k]]
    print(key, "failed", failures, "pinned errors", err, flush=True)
    return dict(key=key, n=state.n, rs=state.rs, spin=info["spin"], tw=tw,
                fit=state.name, modelSHA256=model_hash, seed=info["seed"], index=idx,
                coordinatesSHA256=hashlib.sha256(x.tobytes()).hexdigest(),
                pinned=obs, projected=projected, errors=errors, failures=failures,
                seconds=time.monotonic()-start)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("key10")
    parser.add_argument("key11")
    parser.add_argument("--bounded", action="store_true", help="Also replay crystal shiftKEY banks")
    parser.add_argument("--banks", type=Path, default=Path("work/day"))
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    th.set_num_threads(1)
    th.set_num_interop_threads(1)
    start = time.monotonic()
    cases = [case(key, tw, args.banks, args.bounded)
             for tw, key in enumerate((args.key10, args.key11))]
    for k in ("n", "rs", "spin", "fit", "modelSHA256"):
        assert cases[0][k] == cases[1][k], k
    assert cases[0]["seed"] != cases[1]["seed"]
    maxima = {}
    for result in cases:
        for values in result["errors"].values():
            for k, v in values.items():
                maxima[k] = max(maxima.get(k, 0), v)
    passed = all(not v["failures"] for v in cases)
    report = dict(cases=cases, passed=passed, maxima=maxima, limits=LIMIT,
                  sourceSHA256=digest(Path(__file__)), baseSHA256=digest(Path(ref.__file__)),
                  torch=str(th.__version__), seconds=time.monotonic()-start,
                  peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    out = args.out or OUT / ("oracle_" + args.key10 + "_" + args.key11 + ".json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(report, allow_nan=False, indent=1) + "\n")
    print(out, "passed", passed, maxima, flush=True)
    if not passed:
        raise SystemExit("Motion oracle threshold exceeded")


if __name__ == "__main__":
    main()
