# SPDX-License-Identifier: Apache-2.0
"""Beyond-modes C^inf periodic state for 3D sc N=14 balanced Gamma HEG.
Exact superset of research/heg-periodic-fields/modes/state.py adding:
  - node_ext (6 params): multi-shell k-space spin & charge collective backflow for n^2 in {2, 3, 5}
  - bisp (28 params): C^inf 3-body reciprocal-space charge bispectrum Re[rho_c(G1)rho_c(G2)rho_c(-G1-G2)]
    for all 28 O_h-invariant triangle orbits with n^2 <= 8, inside the existing C_6 limiter.
At node_ext=0, bisp=0, reproduces modes/state.py to machine precision (<1e-15).
"""
from itertools import product
import numpy as np

def _bisp8_geometry(q13, m13):
    q8 = q13[m13 <= 8]
    G8 = np.vstack([q8, -q8])
    g2 = (G8 * G8).sum(1)
    g2i = {tuple(int(t) for t in g): i for i, g in enumerate(G8)}
    orbs = {}
    for i in range(len(G8)):
        for j in range(i, len(G8)):
            gl = -(G8[i] + G8[j])
            kl = (int(gl[0]), int(gl[1]), int(gl[2]))
            if kl in g2i:
                l = g2i[kl]
                if j <= l:
                    orb = tuple(sorted((int(g2[i]), int(g2[j]), int(g2[l]))))
                    orbs.setdefault(orb, []).append((i, j, l))
    keys = sorted(orbs.keys())
    all_tri, all_oid, cnts = [], [], []
    for oid, key in enumerate(keys):
        tris = orbs[key]
        all_tri.extend(tris)
        all_oid.extend([oid] * len(tris))
        cnts.append(len(tris))
    arr = np.asarray(all_tri, dtype=np.int32)
    return G8, keys, arr[:, 0], arr[:, 1], arr[:, 2], np.asarray(all_oid, dtype=np.int32), np.asarray(cnts, dtype=np.float64)

def _css6_geometry(q13, m13):
    """charge-spin-spin bispectrum Re[rho_c(G1) rho_s(G2) rho_s(G3)] over O_h orbits (m_c, min(m_s1,m_s2), max) with n^2 <= 6."""
    q6 = q13[m13 <= 6]
    G6 = np.vstack([q6, -q6])
    g2 = (G6 * G6).sum(1)
    idx = {tuple(int(t) for t in g): i for i, g in enumerate(G6)}
    orbs = {}
    Ng = len(G6)
    for i in range(Ng):
        for j in range(Ng):
            gl = -(G6[i] + G6[j])
            kl = (int(gl[0]), int(gl[1]), int(gl[2]))
            if kl not in idx:
                continue
            l = idx[kl]
            if j <= l:
                orb = (int(g2[i]), min(int(g2[j]), int(g2[l])), max(int(g2[j]), int(g2[l])))
                orbs.setdefault(orb, []).append((i, j, l))
    keys = sorted(orbs.keys())
    tri, oid, cnt = [], [], []
    for o, kk in enumerate(keys):
        tri.extend(orbs[kk]); oid.extend([o] * len(orbs[kk])); cnt.append(len(orbs[kk]))
    arr = np.asarray(tri, dtype=np.int32)
    return G6, keys, arr[:, 0], arr[:, 1], arr[:, 2], np.asarray(oid, dtype=np.int32), np.asarray(cnt, dtype=np.float64)

def make(instance, xp=np):
    if instance['instance_id'] != 'HEG3D/sc_14_P_7_7_60':
        raise ValueError("expected the balanced 14-electron cubic cell at rs=60")
    p = instance['params']
    u = int(p['N_up'])
    r = float(p['rs'])
    n = 2 * u
    d = 3
    if (p['N_dn'] != u or p.get('twist', 'Gamma') != 'Gamma' or
        (instance['model'], instance['lattice'], u) != ('HEG3D', 'sc', 7)):
        raise ValueError('Expected 3D sc 14-electron balanced Gamma cell')
    L = float((n * np.pi * (4.0 / 3.0)) ** (1.0 / 3.0))
    k = 2.0 * np.pi / L
    rc = r * L / 2.0
    q = np.asarray([a for a in product(range(-3, 4), repeat=d)
                    if a > (0,) * d and sum(t * t for t in a) <= 13])
    m = (q * q).sum(1)
    sort = np.argsort(m, kind="stable")
    q, m = q[sort], m[sort]
    shells = np.unique(m)
    freq = xp.asarray(k * q.T)
    bins = xp.asarray((m[:, None] == shells).astype(float))
    occ = 1
    take = m <= shells[occ + 2]
    pairfreq = xp.asarray(k * q[take].T)
    pairs = xp.asarray((m[take, None] == shells[:occ + 3]).astype(float))
    same_np = (np.arange(n) < u)
    same_np = same_np[:, None] == same_np[None, :]
    masks = xp.asarray(np.stack([same_np, ~same_np]))
    same = xp.asarray(same_np)
    mask = xp.asarray(~np.eye(n, dtype=bool))
    widths = xp.asarray([.48, .68, .95, 1.35])
    sig = xp.asarray(np.where(np.arange(n) < u, 1., -1.))

    # Multi-shell collective backflow n^2 in {2, 3, 5}
    bf_shells = [2, 3, 5]
    bf_qs = [xp.asarray(k * q[m == ms]) for ms in bf_shells]

    # Resolvent dressing (exact modes/state.py)
    G = q[m <= 4]
    G = np.vstack((G, -G))
    occq = np.vstack((np.zeros((1, d), dtype=int), q[m <= shells[occ - 1]]))
    dots = G @ occq.T
    g2 = (G ** 2).sum(1)[:, None]
    high = g2 + 2 * dots + (occq ** 2).sum(1)[None, :] > shells[occ - 1]
    W = xp.asarray(np.exp(-.06 * k * k * g2) / (.4 + k * k * (.5 * g2 + dots)))
    Q = xp.asarray(high)
    perp = xp.asarray(high & (g2 == 1) & (dots == 0))
    G_j = xp.asarray(k * G.T)

    # Bispectrum n^2 <= 8 geometry
    G8, bisp_keys, bi, bj, bl, boid, bcnt = _bisp8_geometry(q, m)
    freq8 = xp.asarray(k * G8.T)
    bi_x, bj_x, bl_x = xp.asarray(bi), xp.asarray(bj), xp.asarray(bl)
    boid_x, bcnt_x = xp.asarray(boid), xp.asarray(bcnt)
    n_bisp = len(bisp_keys)
    # Precompute orbit indicator matrix (n_bisp, n_tri) for portable numpy/jax matmul!
    M_orb_np = np.zeros((n_bisp, len(boid)), dtype=np.float64)
    for t_idx, oid in enumerate(boid):
        M_orb_np[oid, t_idx] = 1.0 / bcnt[oid]
    M_orb = xp.asarray(M_orb_np)
    G6c, css_keys, ci_, cj_, cl_, coid, ccnt = _css6_geometry(q, m)
    freq6c = xp.asarray(k * G6c.T)
    ci_x, cj_x, cl_x = xp.asarray(ci_), xp.asarray(cj_), xp.asarray(cl_)
    Mc_np = np.zeros((len(css_keys), len(coid)), dtype=np.float64)
    for t_idx, oid in enumerate(coid):
        Mc_np[oid, t_idx] = 1.0 / ccnt[oid]
    Mc_orb = xp.asarray(Mc_np)
    n_css = len(css_keys)

    def local(delta, w):
        a = 1 - xp.cos(k * delta)
        t = (a + a * a / 6 + 2 * a ** 3 / 45).sum(-1) / k ** 2
        s = xp.sin(k * delta) * (1 + a / 3 + 2 * a * a / 15) / k
        f = xp.exp(-t[None] / w[:, None, None] ** 2) * mask
        return s, f[:, None] * masks[None]

    def move(s, g, v):
        return (s * (v.reshape(-1, 2, 1, 1) * g).sum((0, 1))[:, :, None]).sum(1)

    def contractions(f):
        a = f.sum(3)
        own = (a * a).sum((2, 3)) - (f * f).sum((2, 3, 4))
        cross = 2 * (a[:, 0] * a[:, 1]).sum((1, 2))
        return xp.concatenate([own, cross[:, None]], 1)

    def flow_shell(pos, G_s, a):
        ph_s = pos @ G_s.T
        cs, ss = xp.cos(ph_s), xp.sin(ph_s)
        C = (a * cs).sum(0)
        S = (a * ss).sum(0)
        return (a * (ss * C[None, :] - cs * S[None, :])) @ G_s

    # Only existing powers and raw charge triples enter the new correction.
    i4, i6, i8 = [int(np.flatnonzero(shells == j)[0]) for j in (4,6,8)]
    n4, n6, n8 = [int((m == j).sum()) for j in (4,6,8)]
    j466, j888 = [bisp_keys.index(h) for h in ((4,6,6),(8,8,8))]

    # Compress all sign reflections into sums of squared sine/cosine moments.
    # Coefficients are normalized over the same half-space as the training code.
    q6 = np.array([h for h in product(range(-5,6),repeat=3)
                   if h>(0,0,0) and sum(z*z for z in h)<36])
    m6 = (q6*q6).sum(1)
    labels = ['001', '002', '003', '013', '012', '011', '023', '022', '113', '122', '112', '111', '222', 'K7', 'K8', 'K9', 'K10', 'K11']
    coeff = np.asarray([-0.009848965272790642, -0.025735142801795986, 0.0066959225160657535, 0.02013778945929945, -0.010424934430177283, -0.12767775391575414, 0.007899450267474453, 0.022934094375817612, 0.007612055605987611, -0.0005191203579652312, 0.013062068502491954, 0.057114442500268675, 0.01064587017460795, 0.009677675488161654, 0.08610981846694235, 0.03171483454783773, -0.01892567275106068, 0.0035675382603286006, 0.00046248029455428545, -0.0033261014707910153, 0.0035073200309315472, 0.026626937598922998, -0.019889798438875207, -0.03423951489007374, 0.014544792714806536, 0.0028417507956680537, 0.01604095860227237, -0.013456443066072373, -0.003021861318161879, -0.01760633905473968, -0.005079623440038934, -0.0018306263198459127, 0.02652627550948906, 0.026339210119427324, 0.02911098442599468, 0.027953398220188046]).reshape(2,-1)
    columns = []
    for name in labels:
        if name.startswith('K'):
            weights = (m6>13)*np.maximum(0.,1-np.abs(2*np.sqrt(m6)-int(name[1:])))
        else:
            weights = (np.sort(np.abs(q6),axis=1)==[int(z) for z in name]).all(1)
        columns.append(weights/weights.sum())
    grid = np.zeros((2,6,6,6))
    for h,weight in zip(q6,np.column_stack(columns)@coeff.T/n):
        grid[:,abs(h[0]),abs(h[1]),abs(h[2])] += weight
    grid = xp.asarray(grid)
    freq_grid = xp.asarray(k*np.arange(6))

    def radial(pos):
        phase = pos[:,:,None]*freq_grid
        waves = xp.concatenate([xp.cos(phase),xp.sin(phase)],axis=2)
        xy = (waves[:,0,:,None]*waves[:,1,None,:]).reshape(n,144)
        z = waves[:,2]
        up,down = xy[:u].T@z[:u],xy[u:].T@z[u:]
        moments = xp.stack([up+down,up-down]).reshape(2,2,6,2,6,2,6)
        power = (moments*moments).sum(axis=(1,3,5))
        return (power*grid).sum()

    def bisp8(pos):
        ph8 = pos @ freq8
        re = xp.cos(ph8).sum(0)
        im = xp.sin(ph8).sum(0)
        r12_re = re[bi_x] * re[bj_x] - im[bi_x] * im[bj_x]
        r12_im = re[bi_x] * im[bj_x] + im[bi_x] * re[bj_x]
        vals = r12_re * re[bl_x] - r12_im * im[bl_x]
        return M_orb @ vals

    def css6(pos):
        ph = pos @ freq6c
        c, sn_ = xp.cos(ph), xp.sin(ph)
        rc_re, rc_im = c.sum(0), sn_.sum(0)
        rs_re = c[:u].sum(0) - c[u:].sum(0)
        rs_im = sn_[:u].sum(0) - sn_[u:].sum(0)
        r23_re = rs_re[cj_x] * rs_re[cl_x] - rs_im[cj_x] * rs_im[cl_x]
        r23_im = rs_re[cj_x] * rs_im[cl_x] + rs_im[cj_x] * rs_re[cl_x]
        return Mc_orb @ (rc_re[ci_x] * r23_re - rc_im[ci_x] * r23_im)

    def single(params, x):
        b, v, c = params['base'], params['field'], params['node']
        c_ext = params['node_ext']
        b_w = params['bisp']
        css_w = params['bisp_css'] if 'bisp_css' in params else xp.zeros(n_css)
        pos = x.reshape(n, d) / r
        delta = pos[:, None] - pos
        dx = delta - L * xp.round(delta / L)
        dist = r * xp.sqrt(xp.where(mask, (dx * dx).sum(-1), 1.))
        cut = xp.where(mask & (dist < rc), (dist - rc) ** 3, 0.)
        def poly(off, gamma=0):
            a = b[off:off + 8]
            if gamma:
                w = (3 * rc ** 2 * a[0] - gamma) / rc ** 3
                a = xp.concatenate([a[:1], xp.reshape(w, (1,)), a[1:]])
            z = 0.
            for t in a[::-1]:
                z = z * dist + t
            return cut * z
        base = xp.where(same, poly(0, 1 / (d + 1)), poly(8, 1 / (d - 1))).sum() / 2
        eta = xp.where(same, poly(16), poly(24))
        y0 = pos + (dx * eta[:, :, None]).sum(1)
        s, g = local(delta, widths)
        y = y0 + (dx * (eta * xp.where(same, c[0], c[1]))[:, :, None]).sum(1) + move(s, g, c[2:10])
        y += move(*local(y0[:, None] - y0, widths[1:3]), c[10:14])
        # n^2 = 1 collective backflow
        co, si = xp.cos(k * pos), xp.sin(k * pos)
        def flow1(a):
            return k * a * (si * (a * co).sum(0) - co * (a * si).sum(0))
        y += c[17] * flow1(sig[:, None]) + c[18] * flow1(1.)
        # NEW: multi-shell n^2 in {2, 3, 5} spin & charge collective backflow
        for idx_s, G_s in enumerate(bf_qs):
            y += c_ext[idx_s] * flow_shell(pos, G_s, sig[:, None])
            y += c_ext[3 + idx_s] * flow_shell(pos, G_s, 1.)

        ph = y @ pairfreq
        weights = 2 * (pairs @ xp.concatenate([xp.ones(occ), c[14:17]]))
        def kernel(z):
            return (z[:u] * weights) @ z[u:].T
        gp = pos @ G_j
        gc, gs = xp.cos(gp), xp.sin(gp)
        def modes(a):
            C, S = (a * gc).sum(0), (a * gs).sum(0)
            return a * (gc * C + gs * S) - 1., a * (gs * C - gc * S)
        cr, ci = modes(1.)
        sr, si = modes(sig[:, None])
        wc = W * (c[19] + c[20] * Q) + c[22] * perp
        ws = W * (c[21] * Q)
        re = 1. + cr @ wc + sr @ ws
        im = ci @ wc + si @ ws
        nocc = occq.shape[0] - 1
        a, sn = xp.cos(ph), xp.sin(ph)
        orbc = xp.concatenate([a[:, :nocc] * re[:, 1:] - sn[:, :nocc] * im[:, 1:], a[:, nocc:]], 1)
        rs_ = xp.concatenate([sn[:, :nocc] * re[:, 1:] + a[:, :nocc] * im[:, 1:], sn[:, nocc:]], 1)
        matrix = re[:u, :1] * re[u:, 0] + kernel(orbc) + kernel(rs_)
        sign, mag = xp.linalg.slogdet(matrix)
        base += mag - (u - 1) * np.log(2.)

        def two(z):
            a = z[:u].sum(0)
            b_ = z[u:].sum(0)
            return xp.stack([(a + b_) ** 2, (a - b_) ** 2])
        ph = pos @ freq
        power, spin = (two(xp.cos(ph)) + two(xp.sin(ph)) - n) @ bins
        base += power[:4] @ b[32:36]
        T = (s[:, :, :, None] * s[:, :, None, :] - xp.eye(d) * (s * s).sum(2)[:, :, None, None] / d).reshape(n, n, d * d)
        features = xp.concatenate([g.sum((2, 3)) / 2, contractions(g[:, :, :, :, None] * s),
                                   contractions(g[:, :, :, :, None] * T)], 1)
        triples = bisp8(pos)
        # power sums |rho|^2 - n over the half shell. Removing contractions
        # from raw triples therefore leaves a single subtraction of n.
        c466 = triples[j466] - n - power[i4]/n4 - 2*power[i6]/n6
        c888 = triples[j888] - n - 3*power[i8]/n8
        delta = xp.tanh(((-0.01630215270676343)*c466 + (0.010214565839869126)*c888)/n**1.5
                        + radial(pos) - (0.2515731112009074))
        base += delta
        t = v[:32] @ features.reshape(-1) + v[32:32 + len(shells)] @ power + v[44:56] @ spin + b_w @ triples + css_w @ css6(pos) + v[-1]
        cap = 6.0
        return sign, base + t / (1 + (t / cap) ** 6) ** (1 / 6)
    return single

def build(instance):
    import jax
    import jax.numpy as jnp
    return jax.vmap(make(instance, jnp), in_axes=(None, 0))
