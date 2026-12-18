# Apache-2.0. Richer O(N^2) Jastrow extensions on top of Z_i^{m,w} for 2D HEG (periodic square cell):
#   Family 1 (xwidth, 15): cross-width 3-body couplings S_{m,w1,w2} / (s_{m,w1} s_{m,w2}) for m in {1,2,3,4,6}, (w1,w2) in {(1.2,2.0),(1.2,3.0),(2.0,3.0)}
#   Family 2a (bispec, 15): bounded cubic bispectrum 4-body invariants B_{m1,m2,w} for (m1,m2) in {(1,1),(1,2),(2,2),(2,4),(3,3)}, w in {1.2,2.0,3.0}
#   Family 2b (quartic, 15): bounded quartic 4-body terms Q_{m,w} for m in {1,2,3,4,6}, w in {1.2,2.0,3.0}
#   Family 3 (highm, 9): higher angular order diagonal 3-body S_{m,w} / s_{m,w}^2 for m in {5,8,12}, w in {1.2,2.0,3.0}
import numpy as np, jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)

WS = (1.2, 2.0, 3.0)
MS_BASE = (1, 2, 3, 4, 6)
W_PAIRS = ((0, 1), (0, 2), (1, 2))
BISPEC_PAIRS = ((1, 1), (1, 2), (2, 2), (2, 4), (3, 3))
MS_HIGH = (5, 8, 12)
MAX_M = 12
SAT_MULT = 3.0

def sat_scale(m, w_rs):
    # Analytic single-neighbor scale at r = 2 r_s (N-independent), multiplied by SAT_MULT
    u = 2.0 / w_rs
    return SAT_MULT * np.exp(-0.5 * u * u) * (u ** m)

def family_slices():
    return {
        'xwidth':  (0, 15),
        'bispec':  (15, 30),
        'quartic': (30, 45),
        'highm':   (45, 54),
    }

def names(families=('xwidth', 'bispec', 'quartic', 'highm')):
    out = []
    if 'xwidth' in families:
        for i1, i2 in W_PAIRS:
            for m in MS_BASE:
                out.append(f'XW_m{m}_w{WS[i1]}_w{WS[i2]}')
    if 'bispec' in families:
        for w in WS:
            for m1, m2 in BISPEC_PAIRS:
                out.append(f'BS_m{m1}_{m2}_w{w}')
    if 'quartic' in families:
        for w in WS:
            for m in MS_BASE:
                out.append(f'Q4_m{m}_w{w}')
    if 'highm' in families:
        for w in WS:
            for m in MS_HIGH:
                out.append(f'HM_m{m}_w{w}')
    return out

def make(n, L, rs, families=('xwidth', 'bispec', 'quartic', 'highm')):
    Lc = L / 2.0
    OFF = jnp.asarray(~np.eye(n, dtype=bool))
    wv = [w * rs for w in WS]
    need_xw = 'xwidth' in families
    need_bs = 'bispec' in families
    need_q4 = 'quartic' in families
    need_hm = 'highm' in families
    max_m = 12 if need_hm else 6
    ms_needed = set()
    if need_xw or need_q4:
        ms_needed.update(MS_BASE)
    if need_bs:
        for m1, m2 in BISPEC_PAIRS:
            ms_needed.update((m1, m2, m1 + m2))
    if need_hm:
        ms_needed.update(MS_HIGH)
    s1 = {(m, iw): float(sat_scale(m, WS[iw])) for iw in range(len(WS)) for m in ms_needed}
    s2 = {k: v * v for k, v in s1.items()}

    def F(x):
        r = x.reshape(n, 2)
        d = r[:, None, :] - r[None, :, :]
        d = d - L * jnp.round(d / L)
        r2 = jnp.sum(d ** 2, axis=-1)
        cut = jnp.where(OFF & (r2 < Lc ** 2), (1.0 - r2 / (Lc ** 2)) ** 3, 0.0)
        z = d[..., 0] + 1j * d[..., 1]

        gs = []
        Zs = {}
        Zt = {}
        ts = {}
        for iw, w in enumerate(wv):
            g = jnp.exp(-r2 / (2.0 * w * w)) * cut
            gs.append(g)
            zw = z / w
            p = jnp.ones_like(zw)
            for m in range(1, max_m + 1):
                p = p * zw
                if m in ms_needed:
                    t = g * p
                    Zi = jnp.sum(t, axis=1)
                    Zs[(iw, m)] = Zi
                    if need_bs or need_q4:
                        Zt[(iw, m)] = Zi / jnp.sqrt(s2[(m, iw)] + jnp.abs(Zi) ** 2)
                    if need_hm and m in MS_HIGH:
                        ts[(iw, m)] = t

        out = []
        if need_xw:
            for i1, i2 in W_PAIRS:
                g12 = gs[i1] * gs[i2]
                r2_scaled = r2 / (wv[i1] * wv[i2])
                p2 = jnp.ones_like(r2_scaled)
                p2_map = {}
                for m in range(1, max(MS_BASE) + 1):
                    p2 = p2 * r2_scaled
                    if m in MS_BASE:
                        p2_map[m] = p2
                for m in MS_BASE:
                    cross = jnp.sum(jnp.real(Zs[(i1, m)] * jnp.conj(Zs[(i2, m)])))
                    diag = jnp.sum(g12 * p2_map[m])
                    out.append(-(cross - diag) / (n * s1[(m, i1)] * s1[(m, i2)]))

        if need_bs:
            for iw in range(len(WS)):
                for m1, m2 in BISPEC_PAIRS:
                    val = jnp.sum(jnp.real(Zt[(iw, m1)] * Zt[(iw, m2)] * jnp.conj(Zt[(iw, m1 + m2)])))
                    out.append(-val / n)

        if need_q4:
            for iw in range(len(WS)):
                for m in MS_BASE:
                    val = jnp.sum(jnp.abs(Zt[(iw, m)]) ** 4)
                    out.append(-val / n)

        if need_hm:
            for iw in range(len(WS)):
                for m in MS_HIGH:
                    Zi = Zs[(iw, m)]
                    t = ts[(iw, m)]
                    out.append(-(jnp.sum(jnp.abs(Zi) ** 2) - jnp.sum(jnp.abs(t) ** 2)) / (n * s2[(m, iw)]))

        return jnp.stack(out)

    def per(x):
        f = F(x)
        df = jax.jacrev(F)(x)
        def hd(i):
            e = jnp.zeros_like(x).at[i].set(1.0)
            return jax.jvp(lambda y: jax.jvp(F, (y,), (e,))[1], (x,), (e,))[1]
        lap = jnp.sum(jax.lax.map(hd, jnp.arange(x.shape[0])), axis=0)
        return f, df, lap

    return F, per

if __name__ == '__main__':
    import sys, json, time, resource
    sys.path.insert(0, '/workspace/hubbard/heg/physics4/three_body_jastrow/cand21n_three_body')
    import patunz_state as P
    inst = json.load(open('/workspace/hubbard/heg/physics4/three_body_jastrow/cand21n_three_body/instance.json'))
    n_up, n_dn, L = P.geometry(inst)
    n = n_up + n_dn; rs = float(inst['params']['rs'])
    d = np.load('/workspace/hubbard/heg/physics4/three_body_jastrow/d21n_raw_s41.npz')
    x0 = jnp.asarray(d['X'][0])

    F, per = make(n, L, rs)
    Fj = jax.jit(F)
    perj = jax.jit(per)

    f0 = np.asarray(Fj(x0))
    f1, df1, lap1 = [np.asarray(v) for v in perj(x0)]

    sh = np.zeros(2 * n)
    sh[0] = L; sh[1] = -L; sh[6] = 2 * L; sh[9] = -L
    per_err = float(np.max(np.abs(np.asarray(Fj(x0 + sh)) - f0)))

    tr = np.tile([0.37 * L, -0.19 * L], n)
    tr_err = float(np.max(np.abs(np.asarray(Fj(x0 + tr)) - f0)))

    perm = np.random.default_rng(42).permutation(n)
    xp = np.asarray(x0).reshape(n, 2)[perm].ravel()
    perm_err = float(np.max(np.abs(np.asarray(Fj(jnp.asarray(xp))) - f0)))

    r0 = np.asarray(x0).reshape(n, 2)
    r_rot = np.stack([-r0[:, 1], r0[:, 0]], axis=-1).ravel()
    rot90_err = float(np.max(np.abs(np.asarray(Fj(jnp.asarray(r_rot))) - f0)))

    # FD Laplacian with h = 1e-3 * rs (optimal for 2nd derivative in fp64)
    h = 1e-3 * rs
    fd_grad = np.zeros((len(f0), 2 * n))
    fd_lap = np.zeros(len(f0))
    for i in range(2 * n):
        e = np.zeros(2 * n); e[i] = h
        fp = np.asarray(Fj(x0 + e))
        fm = np.asarray(Fj(x0 - e))
        fd_grad[:, i] = (fp - fm) / (2 * h)
        fd_lap += (fp + fm - 2 * f0) / (h ** 2)
    grad_relerr = float(np.max(np.abs(fd_grad - df1) / (np.abs(df1) + 1e-4 * np.max(np.abs(df1), axis=1, keepdims=True))))
    lap_relerr = float(np.max(np.abs(fd_lap - lap1) / (np.abs(lap1) + 1e-4 * np.abs(lap1).max())))

    res = dict(
        n_features=len(f0),
        f0_min=float(f0.min()), f0_max=float(f0.max()),
        periodic_err=per_err,
        translation_err=tr_err,
        permutation_err=perm_err,
        rot90_err=rot90_err,
        grad_fd_relerr=grad_relerr,
        lap_fd_relerr=lap_relerr,
    )
    print(json.dumps(res, indent=2))
    json.dump(res, open('/workspace/hubbard/heg/physics5/beyond_3b_jastrow/unit_tests.json', 'w'), indent=2)
