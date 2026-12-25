"""CPU float64 capped 64 and 128 oracle. Only the optional comparator imports the native evaluator."""

import argparse
import hashlib
import itertools
import json
import os
from pathlib import Path
import resource
import time

os.environ["CUDA_VISIBLE_DEVICES"] = ""
import numpy as np
from scipy.special import erfc
import torch as th

RS = 30
DATA = Path("day/data")
DEFAULT_BANKS = Path("/tmp/heg-release/research/heg-periodic-fields/work/day")
DT = th.float64


def read(name):
    return json.loads((DATA / (name + ".json")).read_text())


def grid(n):
    return np.asarray(list(itertools.product(range(-n, n + 1), repeat=2)))


def tensor(a):
    return th.as_tensor(a, dtype=DT, device="cpu")


def cell(n=128):
    # Primitive triangular cell of area pi, in r_s bohr.
    a = np.sqrt(2 * np.pi / np.sqrt(3.0))
    primitive = a * np.array([[1.0, 0.0], [0.5, np.sqrt(3.0) / 2]])
    assert n in (64, 128)
    subcell = np.array([[12, -8], [-2, 12]]) if n == 128 else 8 * np.eye(2)
    return primitive, subcell @ primitive


def occupied(B, tw, n=128):
    # Fill the FULL shifted reciprocal disk before reducing by inversion.
    bits = np.array([1, tw])
    indices = grid(20)
    k = (indices + bits / 2) @ B
    norm2 = (k**2).sum(1)
    order = np.lexsort((indices[:, 1], indices[:, 0], norm2.round(10)))
    assert norm2[order[n]] - norm2[order[n - 1]] > 1e-7
    g = indices[order[:n]]
    assert set(map(tuple, g)) == set(map(tuple, -g - bits))
    k = (g[g[:, 0] >= 0] + bits / 2) @ B
    assert k.shape == (n // 2, 2)
    return k


class Density:
    """Read the full mesh by knot location. Sum signed q and ordered cubic legs."""

    def __init__(self, primitive, B, model):
        n = model["n"]
        assert model["basis"] == {"cut": 1.3, "mesh": n}
        reciprocal = 2 * np.pi * np.linalg.inv(primitive).T
        star = np.vstack([reciprocal, reciprocal.sum(0)])
        G = np.linalg.norm(star[0])
        indices = grid(32)
        length = np.linalg.norm(indices @ B, axis=1)
        indices = indices[(length > 0) & (length <= 1.3 * G + 1e-8)]
        assert np.abs(indices).max() < 32
        loc = {tuple(k): i for i, k in enumerate(indices)}
        q = indices @ B
        self.q = tensor(q)
        # Lookup by geometric distance, independent of label rounding tie rules.
        labels = [name.split("_") for name in model["names"]]
        knots = np.array([[float(a), float(b)] for _, a, b in labels])
        kinds = np.array([kind for kind, _, _ in labels])
        assert len(labels) == len(model["w"])
        seen = set()

        def get(kind, x, y):
            err = np.maximum(abs(knots[:, 0] - x), abs(knots[:, 1] - y))
            (idx,) = np.flatnonzero((kinds == kind) & (err < 1e-9))
            seen.add(idx)
            return model["w"][idx]

        pairs = []
        for vector in q:
            r = np.linalg.norm(vector)
            phi = np.arctan2(vector[1], vector[0])
            theta = abs(phi - np.rint(3 * phi / np.pi) * (np.pi / 3))
            w = get("pair", r / G * np.cos(theta), r / G * np.sin(theta))
            pairs.append(w / (2 * n * r**1.5))
        self.pair = tensor(pairs)
        triples, coeff = [], []
        for v in np.vstack((star, -star)):
            h = np.rint(v @ np.linalg.inv(B)).astype(int)
            c = loc[tuple(h)]
            assert np.linalg.norm(q[c] - v) < 1e-9
            for a, g in enumerate(indices):
                b = loc.get(tuple(-h - g))
                if b is None:
                    continue
                # (q_a - q_b)/2 = q_a + G/2. All three momenta sum to zero.
                u = q[a] + 0.5 * v
                longitudinal = abs(u @ v) / G**2
                transverse = abs(u[0] * v[1] - u[1] * v[0]) / G**2
                triples.append((a, b, c))
                coeff.append(get("tri", longitudinal, transverse) / (4 * n**2))
        assert len(seen) == len(labels)
        self.legs = th.tensor(triples, dtype=th.long, device="cpu").T
        self.cubic = tensor(coeff)

    def __call__(self, x):
        phase = x @ self.q.T
        rho = th.complex(phase.cos().sum(0), phase.sin().sum(0))
        r, s, t = (rho[leg] for leg in self.legs)
        return self.pair @ (rho.real.square() + rho.imag.square()) + self.cubic @ (
            r * s * t
        ).real


def centers(i, j, fields, parity, n):
    # fields[e, Cartesian component, channel]. Each edge contributes at both ends.
    zero = fields.new_zeros((n,) + fields.shape[1:])
    return zero.index_add(0, i, fields).index_add(0, j, parity * fields)


def distinct(i, j, fields, parity, n):
    # Remove both copies of every self-contraction from the Gram matrix.
    z = centers(i, j, fields, parity, n).flatten(0, 1)
    edge = fields.flatten(0, 1)
    return z.T @ z - 2 * (edge.T @ edge)


def gate(z, scale, order):
    v = z / scale
    u = v / th.sqrt(1 + v.square())
    y = th.asinh(v) + u**3 / 6
    if order == 2:
        y = y + (7 / 40) * u**5
    return scale * y


class Cap:
    def __init__(self, tw, name="cap128"):
        assert tw in (0, 1)
        self.name = name
        m = read(name)
        self.n = n = m["n"]
        assert n in (64, 128) and (m["rs"], m["spin"]) == (RS, "gasP")
        self.K = 1.0e6 / (2 * n * RS**2)
        self.inner, self.ceiling, self.width = (2, -7.5, 2) if n == 128 else (1, -3.75, 4)
        assert (m["ceiling"], m["inverseWidth"]) == (self.ceiling, self.width)
        if name in ("gridG128r30D","gridG128r30Smooth"):
            assert n == 128 and m["parent"] == ("gridG128r30C" if name.endswith("D") else "gridG128r30D")
            assert all(m[k] == read("cap128")[k] for k in ("basis","names"))
        elif n == 128:
            assert name == "cap128" and m["parent"] == "last128"
            parent = read("last128")
            assert all(m[k] == parent[k] for k in ["params", "names", "basis", "w"])
        p = np.array(m["params"])
        assert p.shape == (105,) and p[99] == n and p[104] == 1
        assert p[40] == p[41] == 1 and p[100] < 6
        assert np.array_equal(p[73:81], p[81:89])
        for a, b in [(24, 29), (32, 39), (47, 52), (55, 62), (65, 72), (102, 104)]:
            assert (p[a:b] == 0).all()
        self.p = tensor(p)
        primitive, L = cell(n)
        self.L = tensor(L)
        self.inv = tensor(np.linalg.inv(L))
        B = 2 * np.pi * np.linalg.inv(L).T
        self.k = tensor(occupied(B, tw, n))
        self.images = tensor(grid(1) @ L)
        self.density = Density(primitive, B, m)
        self.i, self.j = th.triu_indices(n, n, 1, device="cpu")
        self.radii = tensor([0.85, 1.2, 1.6, 2.15, 2.65, 3.04, 4.1, 5.5, 7.58])

    def bonds(self, x, cutoff):
        d = x[self.i] - x[self.j]
        d = d - th.round(d @ self.inv) @ self.L
        # In the 64 cell the largest shell extends beyond half the cell height.
        # Pick the nearest of the nine adjacent images for this shell. The
        # shorter fields and all 128-cell fields fit inside the central box.
        if self.n == 64 and cutoff > 6:
            with th.no_grad():
                near = (d[:, None] - self.images).square().sum(2).argmin(1)
            d = d - self.images[near]
        d2 = d.square().sum(1)
        active = d2 < cutoff**2
        return self.i[active], self.j[active], d[active], d2[active]

    def gates(self, x):
        p = self.p
        i, j, d, r2 = self.bonds(x, 3)
        u, t = d / 3, r2 / 9
        z = t - 0.42
        h = (1 - t[:, None]) ** 3 * th.stack(
            (th.ones_like(t), z, z**2, z**3, z**4), 1
        )
        moments = h.sum(0)
        dip = distinct(i, j, u[:, :, None] * h[:, None, :2], -1, self.n)
        # Orthonormal components of the 2D traceless symmetric tensor.
        a, b = u.unbind(1)
        q = th.stack((a * a - b * b, 2 * a * b), 1) / np.sqrt(2)
        quad = distinct(i, j, q[:, :, None] * h[:, None, :2], 1, self.n)
        tri = ([0, 1, 1], [0, 0, 1])
        first = p[39] + moments @ p[19:24] + dip[tri] @ p[29:32]
        second = p[72] + moments @ p[42:47] + dip[tri] @ p[52:55] + quad[tri] @ p[62:65]
        return gate(first, p[40], 1), gate(second, self.inner, 2)

    def mix(self, x):
        p = self.p
        i, j, d, t = self.bonds(x, 6)
        r = th.sqrt(t)
        R = th.sqrt(t + 0.09)
        G = th.exp(-t)
        P = (3.5 / (1 + 2.5 * R)) ** 2 / R
        rad = th.stack((G, t * G, P), 1) * (1 - (t[:, None] / 36) ** 4) ** 3
        gram = distinct(i, j, d[:, :, None] * rad[:, None], -1, self.n)
        channels = gram[[0, 1, 2, 0, 0, 1], [0, 1, 2, 1, 2, 2]]
        mixed = th.asinh(p[98] + p[89:95] @ channels)
        poly = p[80]
        for c in reversed(p[73:80].unbind()):
            poly = poly * r + c
        flow = poly * (r - p[100]).clamp_max(0) ** 3 + rad @ p[95:98]
        return x + centers(i, j, flow[:, None] * d, -1, self.n), mixed

    def logabs(self, x):
        p = self.p
        r = self.bonds(x, 7.58)[3].sqrt()
        z = r[:, None] / self.radii
        pair = ((1 - z).clamp_min(0) ** 4 * (1 + 4 * z)).sum(0) @ (p[1:10] + p[10:19])
        cusp = -(RS / 3) * (1.3 / 6) * (1 - r / 1.3).clamp_min(0).pow(6).sum()
        first, second = self.gates(x)
        arg = self.width * (second - self.ceiling)
        cap = second - th.logaddexp(second.new_zeros(()), arg) / self.width
        y, mixed = self.mix(x)
        phi = y @ self.k.T
        orbital = th.stack((phi.cos(), phi.sin()), 2).reshape(self.n, self.n)
        sign, logdet = th.linalg.slogdet(orbital)
        log = logdet + pair + cusp + first + cap + mixed + self.density(x)
        return sign, log, second


def ewald(x, split):
    """Neutral 2D cell with the 1/r interaction, full image sums, in µHa/e."""
    n = len(x)
    _, L = cell(n)
    inv = np.linalg.inv(L)
    area = np.linalg.det(L)
    alpha = split / np.sqrt(area)
    i, j = np.triu_indices(n, 1)
    d = x[i] - x[j]
    d = d - np.rint(d @ inv) @ L
    energy = -n * alpha / np.sqrt(np.pi) - n**2 * np.sqrt(np.pi) / (alpha * area)
    for shift in grid(3) @ L:
        r = np.linalg.norm(d + shift, axis=1)
        energy += np.sum(erfc(alpha * r) / r)
        if shift.any():
            distance = np.linalg.norm(shift)
            energy += 0.5 * n * erfc(alpha * distance) / distance
    q = grid(16) @ (2 * np.pi * inv.T)
    q = q[np.any(q != 0, axis=1)]
    length = np.linalg.norm(q, axis=1)
    rho = np.exp(1j * (x @ q.T)).sum(0)
    energy += (np.pi / area) * np.sum(abs(rho) ** 2 * erfc(length / (2 * alpha)) / length)
    return float(energy * 1e6 / (n * RS))


def evaluate(state, x):
    """Return all first derivatives and the Hessian trace without a random probe."""
    a = tensor(x).clone().requires_grad_(True)
    sign, log, gate_value = state.logabs(a)
    (grad,) = th.autograd.grad(log, a, create_graph=True)
    g = grad.flatten()
    diag = np.empty(g.numel())
    for k in range(g.numel()):
        (row,) = th.autograd.grad(g[k], a, retain_graph=k + 1 < g.numel())
        diag[k] = row.reshape(-1)[k].item()
    score = g.detach().numpy()
    lap = float(diag.sum())
    norm2 = float(score @ score)
    kinetic = -state.K * (lap + norm2)
    potential = ewald(x, 3.6)
    details = dict(
        sign=int(sign.item()), log=log.item(), gate=gate_value.item(),
        gradMax=float(np.abs(score).max()), logTrace=lap, kinetic=kinetic,
        potential=potential, energy=kinetic + potential, balance=kinetic - state.K * norm2,
    )
    return details, score


def samples(state, tw, banks):
    # Verify provenance separately for the two source states. Coordinates and
    # rows on the uncapped bank are stress tests only for the capped trial.
    n = state.n
    assert n == 128
    for family, name, seed in (("freshCap", "cap128", 763000), ("recover", "last128", 760000)):
        key = family + "1" + str(tw)
        info = read(key)
        assert info["valid"] and info["fit"] == name and info["seed"] == seed + 100 * tw
        assert (info["n"], info["tw"], info["rs"], info["spin"]) == (n, tw, RS, "gasP")
        p = state.p.numpy().copy()
        p[101] = tw
        np.testing.assert_array_equal(info["p"], p)
        np.testing.assert_allclose(info["occupied"], state.k.numpy(), rtol=0, atol=1e-13)
        with np.load(banks / (key + ".npz"), allow_pickle=False) as bank:
            x, y = bank["x"], bank["rows"]
        shape = (info["chainCount"], info["count"])
        assert shape == (16, 1792) and x.shape == shape + (n, 2) and y.shape == shape + (8,)
        assert x.dtype == y.dtype == np.float64
        if family == "freshCap":
            # Same chain and relative time at both twists. No energy selection.
            yield "fresh", key, (3, 896), x[3, 896].copy(), y[3, 896].copy()
            continue
        gates = {}
        for c in range(shape[0]):
            for step in range(0, shape[1], 256):
                gates[c, step] = state.gates(tensor(x[c, step]))[1].item()
        low, high = min(gates, key=gates.get), max(gates, key=gates.get)
        assert gates[low] < -7.5 and gates[high] > 0, (gates[low], gates[high])
        for label, idx in (("low", low), ("high", high)):
            yield label, key, idx, x[idx].copy(), y[idx].copy()
        # Stress the cap curvature rather than only the saturated regimes.
        # This synthetic point is deliberately excluded from every MC average.
        base, step = x[low], x[high] - x[low]
        step = step - np.rint(step @ state.inv.numpy()) @ state.L.numpy()
        left, right = 0.0, 1.0
        for _ in range(55):
            frac = 0.5 * (left + right)
            probe = base + frac * step
            raw = state.gates(tensor(probe))[1].item()
            if raw < -7.5:
                left = frac
            else:
                right = frac
        assert abs(raw + 7.5) < 1e-8
        yield "transition", key, dict(low=low, high=high, fraction=frac), probe, None


def transition64(state, x):
    """Reach maximum cap curvature starting near a physical draw.

    Move along the raw gate score, independent of any native local energy.
    Fall back to interpolating toward another draw or clustered endpoints
    only if the score path cannot bracket the target.
    """
    def offset(a):
        return state.gates(a)[1] - state.ceiling

    def root(a, b):
        if offset(a).item() > 0:
            a, b = b, a
        assert offset(a).item() <= 0 <= offset(b).item()
        for _ in range(55):
            mid = (a + b) * 0.5
            if offset(mid).item() < 0:
                a = mid
            else:
                b = mid
        assert abs(offset(mid).item()) < 1e-8
        return mid.numpy()

    stride = max(1, x.shape[1] // 8)
    points = {(c, t): offset(tensor(x[c, t])).item()
              for c in range(len(x)) for t in range(0, x.shape[1], stride)}
    idx = min(points, key=lambda z: abs(points[z]))
    start = tensor(x[idx])
    meta = dict(start=idx, initialGate=points[idx] + state.ceiling)
    a = start
    for j in range(96):
        u = a.detach().requires_grad_(True)
        delta = offset(u)
        val = delta.item()
        if abs(val) < 1e-9:
            return dict(meta, method="score", steps=j), a.numpy()
        (g,) = th.autograd.grad(delta, u)
        size = th.linalg.vector_norm(g, dim=1).max().item()
        if not size > 1e-14:
            break
        direction = (-1 if val > 0 else 1) * g / size
        for k in range(12):
            b = a + (0.12 / 2**k) * direction
            end = offset(b).item()
            if val * end <= 0:
                return dict(meta, method="score", steps=j + 1), root(a, b)
            if abs(end) < abs(val):
                a = b
                break
        else:
            break

    other = min(points, key=points.get) if points[idx] > 0 else max(points, key=points.get)
    if points[idx] * points[other] <= 0:
        dx = tensor(x[other]) - start
        dx = dx - th.round(dx @ state.inv) @ state.L
        return dict(meta, method="bank", other=other), root(start, start + dx)

    # Deliberately compress a neighborhood into two distinct clouds. No
    # determinant at the synthetic endpoint is used in the calculation.
    d = start - start[0]
    d = d - th.round(d @ state.inv) @ state.L
    order = d.square().sum(1).argsort()
    for count in (8, 16, 24, 32, 48, 64):
        ids = order[:count]
        for sep in (0.8, 1.3, 1.8):
            b = start.clone()
            b[ids] -= 0.97 * d[ids]
            b[ids[::2], 0] += 0.5 * sep
            b[ids[1::2], 0] -= 0.5 * sep
            if points[idx] * offset(b).item() <= 0:
                return dict(meta, method="cluster", count=count, separation=sep), root(start, b)
    raise ValueError(f"64 gate could not reach {state.ceiling} from {meta}")


def samples64(state, tw, banks, key):
    info = read(key)
    assert info["valid"] and info["fit"] == state.name
    assert (info["n"], info["tw"], info["rs"], info["spin"]) == (64, tw, RS, "gasP")
    p = state.p.numpy().copy()
    p[101] = tw
    np.testing.assert_array_equal(info["p"], p)
    np.testing.assert_allclose(info["occupied"], state.k.numpy(), rtol=0, atol=1e-13)
    with np.load(banks / (key + ".npz"), allow_pickle=False) as bank:
        x, y = bank["x"], bank["rows"]
    shape = (info["chainCount"], info["count"])
    assert x.shape == shape + (64, 2) and y.shape == shape + (8,)
    assert x.dtype == y.dtype == np.float64
    idx = min(3, shape[0] - 1), shape[1] // 2
    yield "fresh", key, idx, x[idx].copy(), y[idx].copy()
    meta, probe = transition64(state, x)
    yield "transition", key, meta, probe, None


LIMITS = dict(
    sign=0., log=1e-7, gradient=1e-7, scaledLogTrace=1e-5, kinetic=1e-5,
    potential=1e-5, energy=2e-5, ewaldSplit=1e-6, sourcePotential=1e-5,
    sourceEnergy=2e-5, sourceKinetic=1e-5, sourceBalance=2e-5,
)


def check(state, tw, case, native):
    label, key, idx, x, row = case
    started = time.monotonic()
    result, score = evaluate(state, x)
    errors = dict(ewaldSplit=abs(result["potential"] - ewald(x, 4.35)))
    if native is not None:
        z = native[state.name].ev(x, 2)[0]
        kin = native[state.name].kinetic(z[None])[0]
        errors.update(
            sign=abs(result["sign"] - z[1]), log=abs(result["log"] - z[0]),
            gradient=np.max(abs(score - z[5:])),
            scaledLogTrace=state.K * abs(result["logTrace"] - z[2]),
            kinetic=abs(result["kinetic"] - kin), potential=abs(result["potential"] - z[4]),
            energy=abs(result["energy"] - (kin + z[4])),
        )
    if row is not None:
        assert row[0] == 1 and row[1] == row[4] and row[3] == row[5]
        errors["sourcePotential"] = abs(result["potential"] - (row[1] - row[2]))
        if label == "fresh":
            e, t, b = (result[k] for k in ("energy", "kinetic", "balance"))
        elif native is not None:
            # A recovered row was measured before adding the ceiling.
            old = native["last128"]
            z = old.ev(x, 2)[0]
            t = old.kinetic(z[None])[0]
            e, b = t + z[4], t - state.K * (z[5:] @ z[5:])
        if label == "fresh" or native is not None:
            errors.update(sourceEnergy=abs(row[1] - e), sourceKinetic=abs(row[2] - t),
                          sourceBalance=abs(row[3] - b))
    failures = [k for k, value in errors.items() if not value <= LIMITS[k]]
    assert np.isfinite(score).all() and result["sign"] != 0
    return dict(
        twist="1" + str(tw), case=label, bank=key, index=idx,
        coordinatesSHA256=hashlib.sha256(x.tobytes()).hexdigest(),
        oracle=result, absError=errors, failures=failures,
        seconds=time.monotonic() - started,
    )


def fixtures(tw):
    rows=json.loads(Path("grid/data/fixtures.json").read_text())
    assert len(rows)==8
    for d in rows:
        if d["t"]==tw:
            x=np.asarray(d["x"],np.float64)
            y=None if d["row"] is None else np.asarray(d["row"],np.float64)
            assert x.shape==(128,2) and hashlib.sha256(x.tobytes()).hexdigest()==d["sha256"]
            yield d["case"],d["key"],d["index"],x,y


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--banks", type=Path)
    parser.add_argument("--twists", nargs="+", choices=["10", "11"], default=["10", "11"])
    parser.add_argument("--check64", nargs=2, metavar=("NAME10", "NAME11"),
                        help="Two 64-electron capped gas measurement keys, in final twist order")
    parser.add_argument("--no-native", action="store_true")
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    if args.check64 and args.twists != ["10", "11"]:
        parser.error("--check64 requires both twists in order 10 11")
    n = 64 if args.check64 else 128
    banks = args.banks or (Path("work/day") if args.check64 else DEFAULT_BANKS)
    args.out = args.out or Path("grid/data/oracle64.json" if args.check64 else "grid/data/oracle.json")
    th.set_num_threads(1)
    th.set_num_interop_threads(1)
    started = time.monotonic()
    cases, models, digests = [], {}, {}
    for twist in args.twists:
        tw = int(twist[1])
        name = read(args.check64[tw])["fit"] if args.check64 else "cap128"
        state = Cap(tw, name)
        assert state.n == n
        models[twist] = name
        digests[twist] = hashlib.sha256((DATA / (name + ".json")).read_bytes()).hexdigest()
        native = None
        if not args.no_native:
            from gas import Gas
            names = [name] if args.check64 else ["cap128", "last128"]
            native = {k: Gas(n, tw, "gasP", k, RS) for k in names}
        source = samples64(state, tw, banks, args.check64[tw]) if args.check64 else (fixtures(tw) if args.banks is None else samples(state, tw, banks))
        for case in source:
            record = check(state, tw, case, native)
            cases.append(record)
            print(twist, record["case"], record["oracle"]["gate"],
                  record["absError"], record["failures"], flush=True)
    maxima = {}
    for case in cases:
        for k, v in case["absError"].items():
            maxima[k] = max(maxima.get(k, 0), v)
    passed = all(not c["failures"] for c in cases)
    summary = dict(
        n=n, rs=RS, spin="gasP", model=models if args.check64 else "cap128", native=not args.no_native,
        modelSHA256=digests if args.check64 else digests[args.twists[0]],
        torch=str(th.__version__), K=state.K, cases=cases, limits=LIMITS, maxAbsError=maxima,
        passed=passed, seconds=time.monotonic() - started,
        peakKiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    )
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(summary, indent=1, allow_nan=False) + "\n")
    if not passed:
        raise SystemExit("Cap audit failed. See " + str(args.out))


if __name__ == "__main__":
    main()
