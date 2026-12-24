"""Static 2D stress screen for pinned amplitudes. No chain or energy estimates."""

from copy import copy

import numpy as np

from common import State, lib

SEED = 914827
WIDTH = (.19, .28, .37, .46)


def _spectrum(s):
    """Fold opposite modes and bound triangles by two or three legs."""
    if not s.fit:
        return {}, []
    b, n = s.basis, int(s.n)
    pair, tri = {}, {}
    for (j, a, k, c), h in zip(b.term, b.coef):
        if c < 0:
            pair[int(a)] = pair.get(int(a), 0.) + h*s.w[j]*n**2
        else:
            key = (int(a), int(k), int(c))
            tri[key] = tri.get(key, 0.) + h*s.w[j]*n**3

    def mode(a):
        g = tuple(map(int, b.g[a]))
        return max(g, (-g[0], -g[1]))

    def upper(legs):
        diag = {mode(a): h for a, h in pair.items()}
        for t, h in tri.items():
            for i in t[:legs]:
                k = mode(i)
                diag[k] = diag.get(k, 0.) + abs(h)/legs
        return sum(max(0., h) for h in diag.values())

    motifs = []
    for sign in (1, -1):
        for t in sorted(tri, key=lambda t: -sign*tri[t]):
            if sign * tri[t] <= 0:
                break
            q = b.q[list(t[:2])]
            if abs(np.linalg.det(q)) > .2 * np.prod(np.linalg.norm(q, axis=1)):
                motifs.append((sign, t, float(tri[t])))
                break
    return dict(quadraticAtPoint=float(sum(pair.values())),
                cubicAtPoint=float(sum(tri.values())),
                cubicAbsBound=float(sum(map(abs, tri.values()))),
                combinedBound=float(min(upper(2), upper(3))),
                targetTriangles=motifs), motifs


def starts(s):
    """Scaled Cartesian coordinates and reproducible labels in row order."""
    assert s.n in (64, 128) and s.d == 2
    n = int(s.n)
    rng = np.random.Generator(np.random.Philox(SEED+n))
    base = getattr(s, "grid", s.site)
    assert base.shape == (n, 2)
    f = base @ np.linalg.inv(s.L)
    center = (f - np.floor(f + .5)) @ s.L
    shift = center.mean(axis=0)
    center -= shift
    _, motifs = _spectrum(s)
    rows, labels = [], []
    for r, width in enumerate(WIDTH):
        jitter = width * rng.normal(size=(n, 2))
        perm = rng.permutation(n)

        def add(name, scale, x, logjac=0.):
            labels.append(dict(id=len(rows), family=name, scale=float(scale),
                               rep=r, logJac=float(logjac)))
            rows.append(x + shift)

        x = center + jitter
        add("ordinary", width, x)
        for t in (.85, .68, .47, .26, .12, .05):
            add("squeeze", t, t*x, 2*n*np.log(t))
        for axis in (0, 1):
            for t in (.50, .15):
                y = x.copy()
                y[:, axis] *= t
                add("slab" + str(axis), t, y, n*np.log(t))
        for size in (n//8, n//4, n//2, n):
            idx = perm[:size]
            y = x.copy()
            y[idx] = jitter[idx]
            add("droplet", size, y)
        for d in (.4, 1., 1.9, 3.):
            y = jitter.copy()
            y[perm[:n//2], 0] += .5*d
            y[perm[n//2:], 0] -= .5*d
            add("doublet", d, y)
        # Pile groups on a subset of sites while retaining Bragg phases.
        for k in (2, 4, 8, 16):
            y = jitter.copy()
            y[perm] += np.repeat(center[perm[:n//k]], k, axis=0)
            add("multisite", k, y)
        for sign, triple, _ in motifs:
            Q = s.basis.q[list(triple[:2])].T
            a = center @ Q / (2*np.pi)
            phase = np.zeros((n, 1))
            if sign < 0:
                phase[perm[:n//2]] = 1/3
                phase[perm[n//2:]] = -1/3
            wells = (np.rint(a-phase) + phase) @ np.linalg.inv(Q) * (2*np.pi)
            for t in (.38, 1.):
                add("triangle+" if sign > 0 else "triangle-", t,
                    wells + t*jitter, 2*n*np.log(t))
    return np.stack(rows), labels


def _amplitudes(s, x):
    # Isolate rows for which the projected LU fails both exact rules.
    try:
        z = s.ev(x)
    except (AssertionError, FloatingPointError, np.linalg.LinAlgError):
        if len(x) == 1:
            return np.full((1, 3), np.nan)
        h = len(x)//2
        return np.vstack((_amplitudes(s, x[:h]), _amplitudes(s, x[h:])))
    return np.column_stack((z[:, 0], z[:, 1], np.max(np.abs(z[:, 5:]), axis=1)))


def _parts(s, x):
    """Measure all gates even when the associated determinant is singular."""
    u = copy(s)
    u.p = s.p.copy()
    lib(u, f"./work/day/scalar{s.n}.so")

    def scalar():
        return State.ev(u, x)[:, 0]

    raw = scalar()
    u.p[42:73] = 0
    first_mix = scalar()
    u.p[19:40] = 0  # Preserve scale and order, p[40:42].
    mix = scalar()
    u.p[89:95] = 0
    u.p[98] = 0
    radial = scalar()
    if getattr(s, "suffix", "") == "cap":
        u.p[:] = s.p
        lib(u, f"./work/day/scalarcap{s.n}.so")
        actual = scalar()
    else:
        actual = raw
    pair = cubic = elastic = np.zeros(len(x))
    if s.fit:
        istri = np.array([k.startswith("tri_") for k in s.basis.names])
        pair = s.basis.ev(x, s.w * ~istri)[:, 0]
        cubic = s.basis.ev(x, s.w * istri)[:, 0]
        if s.elastic is not None:
            elastic = s.elastic.ev(x, s.ew)[:, 0]
    vals = dict(radial=radial, first=first_mix-mix, mixed=mix-radial,
                secondRaw=raw-first_mix, second=actual-first_mix,
                pair=pair, cubic=cubic, elastic=elastic,
                envelope=actual+pair+cubic+elastic)
    if not all(np.isfinite(v).all() for v in vals.values()):
        raise FloatingPointError("nonfinite scalar on static crowding probe")
    return vals


def _hadamard(s):
    if hasattr(s, "grid"):
        return float(sum(.5*k*np.log(k/2) for k in (s.up, s.n-s.up) if k))
    assert s.p[0] >= 0
    return float(.5*s.n*np.log(s.n))


def probe(s, reference=None):
    """JSON-ready stress report. Optional reference is a scaled coordinate bank."""
    x, meta = starts(s)
    active = len(x)
    if reference is not None:
        ref = np.asarray(reference, dtype=np.float64).reshape(-1, s.n, 2)
        idx = np.linspace(0, len(ref)-1, min(len(ref), 64), dtype=int)
        x = np.concatenate([x, ref[idx]])
        for i in idx:
            meta.append(dict(id=len(meta), family="bank", scale=1., rep=int(i), logJac=0.))
    v, sign, score = _amplitudes(s, x).T
    parts = _parts(s, x)
    b, _ = _spectrum(s)
    ok = np.isfinite(v) & np.isfinite(score) & (np.abs(sign) == 1)
    labels = np.array([m["family"] for m in meta])
    ref = (labels == "ordinary") | (labels == "bank")
    test = ~ref
    flags = []
    if not np.any(ok & ref):
        raise ValueError("No usable ordinary reference in static probe")
    best = int(np.argmax(np.where(ok & ref, v, -np.inf)))
    jac = np.array([m["logJac"] for m in meta])
    adj = 2*(v-v[best]) + jac
    upper = parts["envelope"] + _hadamard(s)
    if np.any(ok & (v > upper + 1e-6)):
        flags.append("envelopeOrBoundMismatch")
    if b and np.max(parts["pair"] + parts["cubic"]) > b["combinedBound"] + 1e-6:
        flags.append("densityBoundMismatch")
    if not np.all(ok[ref]):
        flags.append("invalidReference")
    if np.any(test & ~ok & (upper > v[best])):
        flags.append("unresolvedSingularRow")
    if not np.any(test & ok):
        flags.append("noUsableStress")
    if np.any(test & ok & (adj > 50)):
        flags.append("largeLocalWeight")
    if np.any(test & ok & (v > v[best] + 25)):
        flags.append("largePointAmplitude")

    def row(i):
        r = dict(meta[i], upper=float(upper[i]), **{k: float(a[i]) for k, a in parts.items()})
        if ok[i]:
            r.update(logAbs=float(v[i]), adjusted=float(adj[i]),
                     logDet=float(v[i]-parts["envelope"][i]), maxScore=float(score[i]))
        return r

    def arg(mask, val):
        return int(np.argmax(np.where(mask, val, -np.inf))) if np.any(mask) else None

    cases = dict(reference=best, point=arg(test & ok, v), adjusted=arg(test & ok, adj),
                 invalid=arg(test & ~ok, upper), cubic=arg(test, parts["cubic"]),
                 rawGate=arg(test, parts["secondRaw"]), gate=arg(test, parts["second"]))
    groups = {}
    for name in dict.fromkeys(labels.tolist()):
        mask = labels == name
        i = arg(mask & ok, v)
        groups[name] = dict(total=int(mask.sum()), invalid=int((mask & ~ok).sum()),
                            bestId=i, maxLogAbs=None if i is None else float(v[i]))
    return dict(n=int(s.n), rs=float(s.rs), spin=s.spin, tw=int(s.tw),
                fit=str(s.fit), suffix=getattr(s, "suffix", ""), seed=SEED+int(s.n),
                starts=active, flags=flags, spectrum=b, groups=groups,
                nullRows=int(((sign == 0) & ~ok).sum()),
                failedRows=int((~ok & (sign != 0)).sum()),
                cases={k: row(i) for k, i in cases.items() if i is not None})

