# SPDX-License-Identifier: Apache-2.0
# Thermal jellium, r_s = 2, theta = 1. Lower certificate by green87945.
# Derived from jjoshua2 #348678 (be95db92, lower_source), in turn
# crediting detochenko #351723, moussan #357520 and chelindos-eng #370239.
# Extended from green87945 #371637 (0bca94b2), retaining both discarded norm deficits.
# Changed: high-mode cross term, shared Simpson tails, fixed-point
# Fourier engine, second-stage K harmonics, grids and checks. See README for proof and attribution.

def lower_cert():
    """Directed-interval two-scale Theorem A, exact rational cell data; no NumPy."""
    from fractions import Fraction as Q
    from math import factorial
    import json
    from mpmath import iv
    iv.dps = 55
    I = iv.mpf
    pi = iv.pi
    sqrt = iv.sqrt
    exp = iv.exp
    log = iv.ln

    def cosh(x):
        return (exp(x) + exp(-x)) / 2

    def v(q):
        return I(q.numerator) / q.denominator

    def exact(x, upper=False):
        s, m, e, bc = x._mpi_[int(upper)]
        need(s in (0, 1) and m >= 0 and (bc >= 0) and (m == 0 or m.bit_length() == bc))
        return Q((-1 if s else 1) * m * (1 << max(e, 0)), 1 << max(-e, 0))

    def low(x):
        return exact(x)

    def high(x):
        return exact(x, True)

    def floorq(x, bits=44):
        return Q(x.numerator * (1 << bits) // x.denominator, 1 << bits)

    def upper(x):
        return v(high(x))

    def need(x):
        if not x:
            raise ArithmeticError('uncertified step')

    def sabs(a, b):
        if a > 0 and b > 0:
            return min(low(a), low(b))
        if a < 0 and b < 0:
            return min(-high(a), -high(b))
        return Q(0)

    def ball(x):
        if x == 0:
            return I(1) / 3
        return (iv.sin(x) - x * iv.cos(x)) / x ** 3

    def grid(spec):
        a = Q(0)
        out = [a]
        for h, e in spec:
            h, e = (Q(h), Q(e))
            m = (e - a) / h
            need(m.denominator == 1)
            out.extend((a + j * h for j in range(1, int(m) + 1)))
            a = e
        return out
    n = 3 / (32 * pi)
    T = (3 * pi * pi * n) ** (I(2) / 3) / 2
    beta = 1 / T
    need(T > I('.45') and T < I('.47'))
    MU = Q('.155007252')
    mu = v(MU)
    need(MU <= Q('.156') and (Q(1,8)+MU)/Q('.45') <= Q('.625'))
    R = Q('1.357688689')
    gs = Q('.578517335')
    gK = Q('.742587199')
    d1 = Q('.796342464')
    d2 = Q('.126483219')
    eps2 = Q('.842027819')
    w0 = Q('.016655864')

    # rigorous trapezoid and tail error bound for these moments (see README)
    step = Q(1, 50)
    ks = [step * j for j in range(1, 700)]
    f = [1 / (1 + exp(beta * (v(k) ** 2 / 2 - mu))) for k in ks]
    g = [sqrt(q * (1 - q)) for q in f]
    wk = [v(step) * v(k) ** 2 / (2 * pi * pi) for k in ks]
    wg = [a * b for a, b in zip(wk, g)]
    wf = [a * b for a, b in zip(wk, f)]
    eps = I('1e-40')

    # Explicit outward checks for the analytic strip/tail bounds in the proof.
    need((pi * I('.45')) ** 2 / I('.94') - I('.625') > I('1.49'))
    need(1 - exp(-I('1.49')) > I('.77'))
    need(exp(I('.625')) / I('.77') < 3 and exp(I('.625') / 2) / I('.77') < 2)
    m0 = 3 * exp(5) * 6 * sqrt(2 * pi)
    need(m0 < I(10000))
    trap = 2 * m0 / (exp(2 * pi * I('.5') / v(step)) - 1)
    ratio = (1 + v(step) / 14) ** 4 * exp(-(28 * v(step) + v(step) ** 2) / I('1.88'))
    need(ratio < 1)
    tail = 3 * v(step) * 14 ** 4 * exp(-I(196) / I('1.88')) / (1 - ratio)
    need(trap + tail < eps)
    m2 = [sum((v(k) ** 2 * x for k, x in zip(ks, ww))) / 3 + eps for ww in (wg, wf)]
    P0 = beta / (6 * pi * pi) * v(step) * sum((v(k) ** 4 * x for k, x in zip(ks, f))) + eps
    z = grid([('.025', '4'), ('.05', '10')])
    q = grid([('.0005', '1.5'), ('.00125', '3'), ('.005', '12'), ('.03', '45')])
    zs = [z[i + 1] - z[i] for i in range(len(z) - 1)]
    qs = [q[i + 1] - q[i] for i in range(len(q) - 1)]

    # High-mode kernel and rank costs. On |Im k| <= 1/2 use Cauchy
    # discs of radius 1/2 centred on the real line. Bound the fourth
    # derivative on each Simpson panel by its left Gaussian and right k.
    kscut = [Q(j, 25) for j in range(30, 90)]
    cuts = [int(x / step) for x in kscut]
    need(all((j % 2 == 0 and j * step == a for j, a in zip(cuts, kscut))))
    end = 700
    need(step * end == 14)
    wg14 = v(step) * 14 ** 2 / (2 * pi * pi) / (2 * cosh(beta * (98 - mu) / 2))
    wft = [I(0)] + wf + [v(step) * 14 ** 2 / (2 * pi * pi) / (1 + exp(beta * (98 - mu)))]

    # Accumulate from 14 downward. Each w already includes the step.

    def simpson(w):
        out = []
        val = I(0)
        for j in range(end - 2, cuts[0] - 1, -2):
            val += (w[j] + 4 * w[j + 1] + w[j + 2]) / 3
            if j <= cuts[-1]:
                out.append(val)
        need(len(out) == len(cuts))
        return out[::-1]
    err = [I(0)] * (end + 1)
    for j in range(end - 2, cuts[0] - 1, -2):
        a = v(step * j) - I('.5')
        b = v(step * (j + 2)) + I('.5')
        M = 3 * b * b * exp(-a * a / I('1.88')) / (2 * pi * pi)
        err[j] = err[j + 2] + v(step ** 5) * 2 * 24 * 16 * M / 180
    err = [err[j] for j in cuts]

    # Bound both omitted continuous tails in absolute value.
    need(3 * I('1.88') * (14 + I('1.88') / 28) * exp(-I(196) / I('1.88')) / (4 * pi * pi) < eps)
    rho = []
    e = []

    # A monotone lower sum for the negative 2 f^2 part of the rank cost.
    bins = [v(step) * v(k - step) ** 2 * y ** 2 / (2 * pi * pi) for k, y in zip(ks, f)]
    for idx, (Kcut, F, E) in enumerate(zip(kscut, simpson(wft), err)):
        rhov = v(Kcut ** 3) / (3 * pi * pi)
        ev = 4 * (F + E + eps) - 2 * sum(bins[cuts[idx]:])
        r = floorq(high(rhov)) + Q(1, 1 << 44)
        a = floorq(high(ev)) + Q(1, 1 << 44)
        need(r > high(rhov) and a > high(ev) and (r > 0) and (a > 0))
        rho.append(r)
        e.append(a)
    need(all((a < b for a, b in zip(rho, rho[1:]))))
    mass = [max(Q(0), w0 - a) for a in e]

    # Pick nonincreasing tangent slopes from the rational majorant hull at w0.
    inds = []
    ts = []
    r = Q(0)
    m = Q(0)
    j0 = 0
    while j0 < len(rho):
        t, j = max((((mass[j] - m) / (rho[j] - r), j) for j in range(j0, len(rho))))
        if t <= 0:
            break
        if ts:
            need(t <= ts[-1])
        need(t < 1)
        inds.append(j)
        ts.append(t)
        r = rho[j]
        m = mass[j]
        j0 = j + 1
    need(ts and all((t > 0 for t in ts)))
    ts.append(Q(0))
    lam = Q(1)
    cost = Q(0)
    for p in range(2, 11):
        lam += ts[0] ** (p - 1)
        cost += sum(((ts[i] ** (p - 1) - ts[i + 1] ** (p - 1)) * e[j] + Q(p - 1, p) * (ts[i] ** p - ts[i + 1] ** p) * rho[j] for i, j in enumerate(inds)))
    need(lam > 1 and cost > 0)

    # round tangent multiplier down and volume surcharge up, preserving every bound
    le, ce = (lam, cost)
    lam = floorq(le)
    cost = floorq(ce) + Q(1, 1 << 44)
    need(lam <= le and cost >= ce and (lam > 1))

    # d_i is the jump in the aggregate tangent slope at cutoff i.
    jumps = [(j, floorq(sum((ts[i] ** p - ts[i + 1] ** p for p in range(1, 10))))) for i, j in enumerate(inds)]
    need(all((d >= 0 for _, d in jumps)))
    # Both positive discarded norm deficits are retained with rounded-down jumps.
    # Completing the same-slice square gives a separate exact spectral rebate.
    need(sum(d for _,d in jumps) < lam)
    nr = I(0)
    for j,ib in enumerate(bins):
        wt = sum(d for i,d in jumps if cuts[i] <= j)
        need(0 <= wt < lam)
        nr += v(2*wt-wt*wt/lam)*ib
    norm_rebate = floorq(low(nr))
    need(norm_rebate > 0)
    cost -= norm_rebate
    print('discarded norm rebate in exponent',str(norm_rebate),flush=True)
    sz = [[], []]
    hs = []
    for zz in z:
        t = v(zz)
        J = [I(1) if not zz else iv.sin(v(k) * t) / (v(k) * t) for k in ks]
        gw = [x * y for x, y in zip(J, wg)]
        sz[0].append(sum(gw) + I([-eps.b, eps.b]))
        fw = [x * y for x,y in zip(J,wf)]
        last = I(1) if not zz else iv.sin(14 * t) / (14 * t)
        sh = simpson([I(0)] + gw + [last * wg14])
        mr = exp(t / 2)
        fh = simpson([I(0)] + fw + [last*wft[-1]])
        sk = sum(fw) + I([-eps.b, eps.b])
        for j,d in jumps:
            E = mr*err[j]+eps
            sk -= v(d/(2*lam))*(fh[j]+I([-E.b,E.b]))
        sz[1].append(sk)
        hs.append([sh[j] + I([-(mr * err[j] + eps).b, (mr * err[j] + eps).b]) for j, _ in jumps])

    # Piecewise constant part returned to the determinant exponent.
    rebate = Q(0)
    micro_rebate = Q(0)
    apoly = []

    def z_integral(A, l, u, p):
        return sum((a * (u ** (p + i) - l ** (p + i)) / (p + i) for i, a in enumerate(A)))

    def average(A, j):
        return 3 * z_integral(A, z[j], z[j + 1], 3) / (z[j + 1] ** 3 - z[j] ** 3)
    for i, weight in enumerate([lam * gs, lam * gK]):
        arr = []
        for j, h in enumerate(zs):
            x, y = (sz[i][j], sz[i][j + 1])
            if x > 0 and y > 0:
                l, r = (low(x), low(y))
            elif x < 0 and y < 0:
                l, r = (-high(x), -high(y))
            else:
                l = r = Q(0)
            err = high(v(h * h) * m2[i] / 8)
            p0, p1 = (floorq(l - err), floorq(r - err))
            if min(p0, p1) <= 0 or (i == 1 and z[j] < Q('.2')):
                arr.append((Q(0), Q(0), Q(0)))
                continue
            slope = (p1 - p0) / h
            intercept = p0 - slope * z[j]
            credit = Q(0)
            if i == 0:
                total = sum((d * max(Q(0), floorq(sabs(x, y) - err)) ** 2 for (_, d), x, y in zip(jumps, hs[j], hs[j + 1])))
                credit = floorq(min(total, lam * min(p0, p1) ** 2))
                rebate += credit * (z[j + 1] ** 3 - z[j] ** 3) / 3
                # Preserve the original a_S polynomial exactly. Reclaim the
                # endpoint-dependent curvature slack only as a constant rebate.
                tail_lines = []
                for (_, d), u, v0 in zip(jumps, hs[j], hs[j + 1]):
                    if u > 0 and v0 > 0:
                        a0, a1 = floorq(low(u)), floorq(low(v0))
                    elif u < 0 and v0 < 0:
                        a0, a1 = floorq(-high(u)), floorq(-high(v0))
                    else:
                        continue
                    tail_lines.append((d, a0, a1))
                for sub in range(16):
                    tl, tu = Q(sub,16), Q(sub+1,16)
                    # Midpoint is a subcell boundary; minimum of squared
                    # offset is at the nearer endpoint on each half.
                    slack = floorq(err * min((2*tl-1)**2,(2*tu-1)**2))
                    pmin = min(p0+(p1-p0)*tl,p0+(p1-p0)*tu)
                    reserve = lam * (2*pmin*slack+slack*slack)
                    emax = err * max(4*tl*(1-tl),4*tu*(1-tu))
                    tail = Q(0)
                    for d,a0,a1 in tail_lines:
                        hmin = max(Q(0),floorq(min(a0+(a1-a0)*tl,a0+(a1-a0)*tu)-emax))
                        tail += d*hmin*hmin
                    extra = floorq(max(Q(0),min(tail-credit,reserve)))
                    need(extra >= 0)
                    micro_rebate += extra*((z[j]+h*tu)**3-(z[j]+h*tl)**3)/3
            arr.append((weight * intercept ** 2 - gs * credit, weight * 2 * intercept * slope, weight * slope ** 2))
        apoly.append(arr)

    # Four times the spatial integral, rounded down.
    credit = floorq(low(16 * pi * v(rebate)))
    need(credit > 0)
    print('cross-term gain in exponent', str(credit), flush=True)
    cost -= credit
    micro_credit = floorq(low(16*pi*v(micro_rebate)))
    need(micro_credit > Q('0.0000025'))
    print('subcell constant rebate in exponent',str(micro_credit),flush=True)
    cost -= micro_credit
    aS_poly, aK_poly = apoly
    aS = [average(p, j) for j, p in enumerate(aS_poly)]
    aK = [average(p, j) for j, p in enumerate(aK_poly)]

    # Fast radial transforms. Integral identities are in README.
    # For x in q, r in z (or vice versa) the product is a multiple
    # of 1/320000. Use angle addition with two cached tables.
    from functools import lru_cache
    A = 1 << 160
    D = 320000

    @lru_cache(None)
    def trig(n):
        arg = v(Q(n, D))

        def down(y):
            d = int(A * low(y))
            need(abs(d) <= A and abs(A * high(y) - d) <= 2)
            return d
        return (down(iv.sin(arg)), down(iv.cos(arg)))

    def pack(a):
        need(abs(a) <= 10 ** 12)
        return int(a * A)

    def pack_row(edge, values):
        row = []
        for r, vec in zip(edge, values):
            if any(vec):
                t = r * D
                need(t.denominator == 1)
                row.append((int(t), tuple((pack(a) for a in vec))))
        need(len(row) < 100000)
        return row

    def unscale(d):
        return v(Q(d, A * A)) + I(['-1e-29', '1e-29'])

    def radial(row, x, poly):

        # Terms 1,3 have cos(rx), terms 2,4 have sin(rx).
        a = b = c = d = 0
        p, h = (x.numerator, x.denominator)
        for m, weights in row:
            n, rem = divmod(p * m, h)
            if rem:
                raise ValueError('bad radial mesh')
            l = n % 4096
            s0, c0 = trig(l)
            s1, c1 = trig(n - l)
            sn = (s0 * c1 + s1 * c0) // A
            cs = (c0 * c1 - s0 * s1) // A
            a += weights[0] * cs
            b += weights[1] * sn
            if poly:
                c += weights[2] * cs
                d += weights[3] * sn
        y = 1 / v(x)
        if poly:
            return y * y * (unscale(a) + y * (unscale(b) + y * (unscale(c) + y * unscale(d))))
        return y * y * (unscale(a) + y * unscale(b))

    def shellmass(coef, edge, norm, p):
        return norm * sum((v(a * (edge[j + 1] ** p - edge[j] ** p)) / p for j, a in enumerate(coef)))

    def transform(coef):
        ds = [-coef[0]] + [coef[j - 1] - coef[j] for j in range(1, len(coef))] + [coef[-1]]
        row = pack_row(q, [(-r * w, w) for r, w in zip(q, ds)])
        norm = 1 / (2 * pi * pi)
        return [shellmass(coef, q, norm, 3)] + [norm * radial(row, x, False) for x in z[1:]]

    def poly_mass(poly, edge, p):
        return sum((z_integral(W, edge[j], edge[j + 1], p) for j, W in enumerate(poly)))

    def poly_transform(poly):
        ds = [tuple((-x for x in poly[0]))] + [tuple((x - y for x, y in zip(poly[j - 1], poly[j]))) for j in range(1, len(poly))] + [poly[-1]]
        terms = [(-r * (a + r * (b + r * c)), a + r * (2 * b + 3 * r * c), 2 * b + 6 * r * c, -6 * c) for r, (a, b, c) in zip(z, ds)]
        row = pack_row(z, terms)
        return [4 * pi * v(poly_mass(poly, z, 3))] + [4 * pi * radial(row, x, True) for x in q[1:]]

    def poly_ranges(poly):
        F = poly_transform(poly)
        a0 = 4 * pi * v(poly_mass(poly, z, 3))
        curv = 4 * pi / 3 * v(poly_mass(poly, z, 5))
        need(high(F[1]) >= low(a0 - curv * v(q[1] ** 2 / 2)) and low(F[1]) <= high(a0))
        return (a0, [(min(low(F[j]), low(F[j + 1])) - high(v(h * h) * curv / 8), max(high(F[j]), high(F[j + 1])) + high(v(h * h) * curv / 8)) for j, h in enumerate(qs)])
    s0, S = poly_ranges(aS_poly)
    k0, K = poly_ranges(aK_poly)

    def bound_B(s0, S, k0, K):
        B = [[], []]
        for j in range(len(qs)):
            l, u = S[j]
            kl, ku = K[j]
            for k, sg in enumerate([1, -1]):
                a = max(Q(0), 2 * (low(s0) + (l if sg == 1 else -u) + low(k0) - ku))
                b = max(a, 2 * (high(s0) + (u if sg == 1 else -l) + high(k0) - kl))
                B[k].append((a, b))
        return B
    B = bound_B(s0, S, k0, K)
    u = []
    for j, h in enumerate(qs):
        left = 3 * ball(v(R * q[j]))
        right = 3 * ball(v(R * q[j + 1]))
        br = max(Q(0), sabs(left, right) - R * R * h * h / 40)
        u.append(max(Q(0), low(beta * 2 * pi * v(br * br) / v(q[j + 1] ** 2))))

    def choose(B, u, delta):
        C = [[], []]
        for k in range(2):
            for j, (_, b) in enumerate(B[k]):
                t = u[k][j]
                c = t / (1 + t * b)
                if b:
                    c = min(c, (1 - delta) / b)
                c = floorq(c)
                need(c * b <= 1 - delta and c / (1 - c * b) <= t)
                C[k].append(c)
        return C
    C = choose(B, [u, u], d1)
    dq = [v(q[j + 1] ** 3 - q[j] ** 3) / (6 * pi * pi) for j in range(len(qs))]
    vol = [4 * pi / 3 * v(z[j + 1] ** 3 - z[j] ** 3) for j in range(len(zs))]

    def determinant(B, C):
        return sum((dq[j] * log(1 - v(C[k][j] * B[k][j][0])) / 2 for k in range(2) for j in range(len(qs))))

    def variances(C):
        Csum = [a + b for a, b in zip(*C)]
        Cdiff = [a - b for a, b in zip(*C)]
        c0 = shellmass(Csum, q, 1 / (2 * pi * pi), 3)
        c2 = shellmass(Csum, q, 1 / (2 * pi * pi), 5) / 3
        Fs = transform(Cdiff)
        Fk = transform(Csum)

        def make(F, sign):
            if sign == -1:
                F = [-x for x in F]
            return [(max(Q(0), low(c0) + min(low(F[j]), low(F[j + 1])) - high(v(h * h) * c2 / 8)), high(c0) + max(high(F[j]), high(F[j + 1])) + high(v(h * h) * c2 / 8)) for j, h in enumerate(zs)]
        return (make(Fs, 1), make(Fk, -1))
    sigS, sigK = variances(C)
    print('first variance ready', len(qs), flush=True)
    det = determinant(B, C)

    # positive Bessel coefficients including explicit j tail, m>12 tail function.

    def bessel(va, ga):
        kap = v(1 - d1) / v(ga * va)
        t = kap / 2
        need(t < I(3))
        coeff = []
        for m in range(13):
            p = t ** m / factorial(m)
            s = p
            for j in range(1, 25):
                p = p * t * t / (j * (j + m))
                s += p
            tail = p * t * t / (25 * (25 + m)) / (1 - t * t / (26 * (26 + m)))

            # exact infinite coefficient lies in [partial sum lower, partial+tail upper]
            si = I([s.a, (s + tail).b])
            coeff.append(si * (1 if m == 0 else 2 * exp(-m * m * v(va) / (2 * v(d1)))))

        def mtail():

            # m>=13 at angle zero, with I_m bounded using exp(t^2).
            r = t * exp(-27 * v(va) / (2 * v(d1))) / 14
            need(r < I(1))
            return upper(2 * exp(t * t) * t ** 13 / factorial(13) * exp(-169 * v(va) / (2 * v(d1))) / (1 - r))
        return (kap, coeff, mtail)

    # Trapezoid bound at either endpoint for small K variance.

    def mk(va):
        h = Q(1, 4)
        G = Q(15)
        sd = sqrt(v(va))
        kap = v(1 - d1) / v(gK * va)
        val = sum((exp(-v(d1) * v(h * j) ** 2 / 2 - kap * (1 - iv.cos(sd * v(h * j)))) for j in range(-60, 61))) * v(h) / sqrt(2 * pi)

        # strip Im g<=2 bound, absolute normalised integral m0
        m0 = exp(2 * v(d1) + kap * (cosh(2 * sd) - 1)) / sqrt(v(d1))
        terr = 2 * m0 / (exp(4 * pi / v(h)) - 1)
        a = G + h
        tail = 2 * v(h) * exp(-v(d1 * a * a) / 2) / (1 - exp(-v(d1 * (2 * a * h + h * h)) / 2)) / sqrt(2 * pi)
        return val + terr + tail
    termK = I(0)
    termS = I(0)
    b2 = []
    b2poly = []
    sdat = []
    bK = []
    bKpoly = []
    kdat = []
    for j in range(len(zs)):
        sl, sh = sigK[j]
        bk = Q(0)
        a = aK[j]
        coeff = []
        if a and sl > Q('.08'):

            # Preserve the dependence on the second field for both K modes.
            ends = []
            for va in (sl, sh):
                kap, co, mtail = bessel(va, gK)
                Z = sum(co) + I([0, mtail().b])
                need(Z > 0)
                L = -log(v(d1)) / 2 - kap + log(Z)
                ends.append((high(v(va) * L), [low(v(va) * c / Z) for c in co]))
            w = max((x[0] for x in ends)) + (sh - sl) ** 2 / (16 * sl)
            coeff = [max(Q(0), floorq(min((x[1][m] for x in ends)))) for m in range(1, 9)]
            curv = sum(((m + 1) ** 2 * c for m, c in enumerate(coeff)))
            bk = floorq(eps2 * a * curv / (1 - d1))
        elif a and sl > 0:
            w = max((high(v(va) * log(mk(va))) for va in (sl, sh))) + (sh - sl) ** 2 / (16 * sl)
        elif a:
            w = high(v(sh) * log(1 / sqrt(v(d1))))
        else:
            w = Q(0)
        bK.append(bk)
        kdat.append(coeff)
        bKpoly.append(tuple((p * bk / a for p in aK_poly[j])) if bk else (Q(0),) * 3)
        termK += vol[j] * 2 * v(aK[j]) / v(1 - d1) * v(w)
        sl, sh = sigS[j]
        if not aS[j]:
            b2.append(Q(0))
            b2poly.append((Q(0), Q(0), Q(0)))
            sdat.append(None)
            continue
        need(sl > 0)

        # Perspective convexity: v log M(v,t)+(v/2)log v convex; endpoint
        # interpolation error <=(sh-sl)^2/(16 sl).
        endpoints = []
        for va in (sl, sh):
            kap, co, mtail = bessel(va, gs)
            tail = mtail()
            N0 = sum(co) + I([0, tail.b])
            need(N0 > 0)
            L0 = -log(v(d1)) / 2 - kap + log(N0)
            endpoints.append((va, co, N0, high(v(va) * L0)))
        err = (sh - sl) ** 2 / (16 * sl)
        constS = max((x[3] for x in endpoints)) + err
        termS += vol[j] * 2 * v(aS[j]) / v(1 - d1) * v(constS)

        # v log ratio <= sh log[1-sum_m c_m(1-cos mt)], coefficient
        # c_m is min of lower endpoint normalized masses, with scale va/sh.
        coeff = [max(Q(0), floorq(min((low(v(va / sh) * co[m] / N0) for va, co, N0, _ in endpoints)))) for m in range(1, 13)]
        need(sum(coeff) < Q(1, 2))
        co = [v(1 - sum(coeff))] + list(map(v, coeff))
        curv = sum((m * m * c for m, c in enumerate(co)))
        b = max(Q(0), floorq(low(v(eps2 * aS[j] * sh / (1 - d1)) * curv)))
        b2.append(b)
        b2poly.append(tuple((p * b / aS[j] for p in aS_poly[j])))
        sdat.append((co, sh))

    # Second Gaussian scale. The K residual uses eight harmonics.
    b0, Bs = poly_ranges(b2poly)
    bk0, Bk = poly_ranges(bKpoly)
    B2 = bound_B(b0, Bs, bk0, Bk)
    rest = [[max(Q(0), u[j] - C[k][j] / (1 - C[k][j] * B[k][j][1])) for j in range(len(qs))] for k in range(2)]
    C2 = choose(B2, rest, d2)
    for k in range(2):
        for j in range(len(qs)):
            need(C[k][j] / (1 - C[k][j] * B[k][j][1]) + C2[k][j] / (1 - C2[k][j] * B2[k][j][1]) <= u[j])
    sig2, sig2K = variances(C2)
    det2 = determinant(B2, C2)
    term2 = I(0)
    print('second stage', sum((bool(x) for x in bK)), det2, flush=True)
    for j, b in enumerate(bK):
        if not b:
            continue
        sl, sh = sig2K[j]
        need(sl > 0)

        def evalK2(va):
            weights = [v((1 - d2) * aK[j] * c / (b * va * (1 - d1))) for c in kdat[j]]
            h = Q(1, 5)
            G = Q(24)
            sd = sqrt(v(va))
            tot = I(0)
            for i in range(121):
                t = v(h * i)
                cc = [I(1), iv.cos(sd * t)]
                for m in range(2, len(weights) + 1):
                    cc.append(2 * cc[1] * cc[-1] - cc[-2])
                loss = sum((c * (1 - x) for c, x in zip(weights, cc[1:])))
                tot += (1 if i == 0 else 2) * exp(-v(d2) * t * t / 2 - loss)
            val = tot * v(h) / sqrt(2 * pi)
            aa = v(min(floorq(low(I('.8') / sd)), Q(2)))
            need(aa > 0)
            lift = sum((c * (cosh(aa * sd * (m + 1)) - 1) for m, c in enumerate(weights)))
            m0 = exp(v(d2) * aa * aa / 2 + lift) / sqrt(v(d2))
            terr = 2 * m0 / (exp(2 * pi * aa / v(h)) - 1)
            a = G + h
            tailg = 2 * v(h) * exp(-v(d2 * a * a) / 2) / (1 - exp(-v(d2 * (2 * a * h + h * h)) / 2)) / sqrt(2 * pi)
            return high(v(va) * log(val + terr + tailg))
        w = max(evalK2(sl), evalK2(sh)) + (sh - sl) ** 2 / (16 * sl)
        term2 += vol[j] * 2 * v(b) / v(1 - d2) * v(w)
    print('K residual integral', term2, flush=True)
    for j, b in enumerate(b2):
        if not b:
            continue
        sl, sh = sig2[j]
        need(sl > 0)
        co, sh1 = sdat[j]

        # This trigonometric polynomial is itself a majorant.
        s = I('1.2')
        Nstrip = sum((c * cosh(s * m) for m, c in enumerate(co)))
        need(Nstrip - co[0] < co[0])

        # Same perspective convexity applied to the fixed real positive
        # R(t)=sum co_m cos(mt) second-scale kernel.

        def evalM2(va):
            power = v((1 - d2) * aS[j] * sh1 / (b * va * (1 - d1)))
            h = Q(1, 5)
            G = Q(24)
            sd = sqrt(v(va))
            tot = I(0)
            for g0 in range(121):
                theta = sd * v(h * g0)
                cc = [I(1), iv.cos(theta)]
                for m in range(2, len(co)):
                    cc.append(2 * cc[1] * cc[-1] - cc[-2])
                Nt = sum((c * x for c, x in zip(co, cc)))
                need(Nt > 0)
                rr = I([Nt.a, min(Nt.b, I(1))])
                tot += exp(-v(d2) * v(h * g0) ** 2 / 2 + power * log(rr)) * (1 if g0 == 0 else 2)
            val = tot * v(h) / sqrt(2 * pi)
            aa = v(min(floorq(low(s / sd)) - Q(1, 1 << 44), Q(2)))
            need(aa > 0 and high(aa * sd) <= Q('1.2'))
            Nlocal = sum((c * cosh(aa * sd * m) for m, c in enumerate(co)))
            m0 = exp(v(d2) * aa * aa / 2) * Nlocal ** power / sqrt(v(d2))
            terr = 2 * m0 / (exp(2 * pi * aa / v(h)) - 1)
            a = G + h
            tailg = 2 * v(h) * exp(-v(d2 * a * a) / 2) / (1 - exp(-v(d2 * (2 * a * h + h * h)) / 2)) / sqrt(2 * pi)
            return high(v(va) * log(val + terr + tailg))
        w = max(evalM2(sl), evalM2(sh)) + (sh - sl) ** 2 / (16 * sl)
        term2 += vol[j] * 2 * v(b) / v(1 - d2) * v(w)
    const = -3 / (5 * v(R)) - 2 * pi / 5 * n * v(R * R)
    ideal = mu - 2 * T / n * P0
    res = const + ideal - T / n * (det + termK + termS + det2 + term2 + v(cost))
    print('strict directed lower interval', res, flush=True)
    need(res > I('-0.81737356'))

    # Return a rational outward endpoint after the full error analysis.
    units = low(res) * 10 ** 8
    units = units.numerator // units.denominator
    need(-81737356 <= units < 0)
    endpoint = '-0.' + str(-units).zfill(8)
    need(Q(endpoint) <= low(res))
    print(json.dumps({'interval': [endpoint, '-0.5306']}))
if __name__ == '__main__':
    lower_cert()
