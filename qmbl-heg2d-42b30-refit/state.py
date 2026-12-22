# HEG2D square_42_P_21_21_30: patunz SJB + spin-resolved three-body/ext Jastrow inside
# bounded periodic-field correction (Grok Bot / Codex periodic-fields, PR #43 parent)
# + gated Codex angular pair/dipole/quadrupole block; coeff/c3/ext + angular refit by Muse (kinetic-metric ridge SR, ridge 0.3, pooled 2048 parent configs).
# Apache-2.0. Prepared by AI systems, not checked by a person.
import numpy as np

def make(instance, xp):
    p = instance["params"]
    up, dn = int(p["N_up"]), int(p["N_dn"])
    n, rs = up + dn, float(p["rs"])
    if (instance["model"], instance["lattice"], p.get("twist", "Gamma")) != ("HEG2D", "square", "Gamma"):
        raise ValueError("Expected HEG2D square Gamma")
    Lrs = float(np.sqrt(np.pi * n)); L = Lrs * rs; Lc = L / 2
    kk = float(2.0 * np.pi / Lrs)
    spin = np.arange(n) < up
    same = xp.asarray(spin[:, None] == spin[None, :])
    off = xp.asarray(~np.eye(n, dtype=bool))
    # closed shell half k (rs units for orbitals, as parent)
    pts = [(a, b) for a in range(-8, 9) for b in range(-8, 9)]
    pts.sort(key=lambda v: (v[0]**2 + v[1]**2, v[1], v[0]))
    occ = pts[:up]; half = [v for v in occ if v[0] > 0 or (v[0] == 0 and v[1] > 0)]
    kh = xp.asarray(np.array(half, float) * (2 * np.pi / Lrs))
    # G shells bohr
    mpts = [(a, b) for a in range(-6, 7) for b in range(-6, 7)]
    shells_vals = sorted(set(a*a + b*b for a, b in mpts if a or b))[:4]
    gshells = [xp.asarray(np.array([(a, b) for a, b in mpts if a*a + b*b == s], float) * (2 * np.pi / L)) for s in shells_vals]
    iu = np.triu_indices(n, 1)

    def spin3_ext(x_bohr, d_bohr, r2):
        # returns c3.F_spin3 + cext.F_ext handled by caller via features
        cut = xp.where(off & (r2 < Lc**2), (1 - r2 / Lc**2) ** 3, 0.0)
        z = d_bohr[:, :, 0] + 1j * d_bohr[:, :, 1]
        blind, spinr, Zs, gs = [], [], {}, {}
        for iw, wrs in enumerate((1.2, 2.0, 3.0)):
            w = wrs * rs
            g = xp.exp(-r2 / (2 * w * w)) * cut; gs[iw] = g
            zw = z / w; pw = zw; pws = {1: pw}
            for m in range(2, 7):
                pw = pw * zw; pws[m] = pw
            for m in (1, 2, 3, 4, 6):
                t = g * pws[m]; Zi = xp.sum(t, 1); Zs[(iw, m)] = Zi
                blind.append(-(xp.sum(Zi.real**2 + Zi.imag**2) - xp.sum(t.real**2 + t.imag**2)) / n)
                tp = xp.where(same, t, 0.0); ta = xp.where(~same, t, 0.0)
                Zp, Za = xp.sum(tp, 1), xp.sum(ta, 1)
                spinr.append(-(xp.sum(Zp.real**2 + Zp.imag**2) - xp.sum(tp.real**2 + tp.imag**2)) / n)
                spinr.append(-(xp.sum(Za.real**2 + Za.imag**2) - xp.sum(ta.real**2 + ta.imag**2)) / n)
                spinr.append(-2.0 * xp.sum(xp.real(Zp * xp.conj(Za))) / n)
        def sat(m, wrs):
            u = 2.0 / wrs; return 3.0 * np.exp(-0.5 * u * u) * (u ** m)
        out = []
        for i1, i2 in ((0, 1), (0, 2), (1, 2)):
            for m in (1, 2, 3, 4, 6):
                cross = xp.sum(xp.real(Zs[(i1, m)] * xp.conj(Zs[(i2, m)])))
                diag = xp.sum(gs[i1] * gs[i2] * (r2 / (((1.2, 2.0, 3.0)[i1] * rs) * ((1.2, 2.0, 3.0)[i2] * rs))) ** m)
                out.append(-(cross - diag) / (n * sat(m, (1.2, 2.0, 3.0)[i1]) * sat(m, (1.2, 2.0, 3.0)[i2])))
        Zt = {}
        for iw, wrs in enumerate((1.2, 2.0, 3.0)):
            for m in (1, 2, 3, 4, 6):
                Zi = Zs[(iw, m)]
                Zt[(iw, m)] = Zi / xp.sqrt(sat(m, wrs) ** 2 + Zi.real**2 + Zi.imag**2)
        for iw, wrs in enumerate((1.2, 2.0, 3.0)):
            for m1, m2 in ((1, 1), (1, 2), (2, 2), (2, 4), (3, 3)):
                out.append(-xp.sum(xp.real(Zt[(iw, m1)] * Zt[(iw, m2)] * xp.conj(Zt[(iw, m1 + m2)]))) / n)
        for iw, wrs in enumerate((1.2, 2.0, 3.0)):
            for m in (1, 2, 3, 4, 6):
                q = Zt[(iw, m)].real**2 + Zt[(iw, m)].imag**2
                out.append(-xp.sum(q * q) / n)
        return xp.stack(blind + spinr), xp.stack(out)

    def angular30(x_bohr):
        r = x_bohr.reshape(n, 2) / rs
        d = r[:, None, :] - r[None, :, :]
        d = d - Lrs * xp.round(d / Lrs)
        rr = d / 3.0; t = xp.sum(rr**2, -1)
        mask = off & (t < 1.0)
        sgn = xp.where(same, 1.0, -1.0)
        w0 = xp.where(mask, (1 - t) ** 3, 0.0); w1 = w0 * (t - 0.42)
        W = [w0, w1, w0 * sgn, w1 * sgn]
        pc, ps, wk = [], [], w0
        for k in range(5):
            if k > 0: wk = wk * (t - 0.42)
            pc.append(xp.sum(wk[iu])); ps.append(xp.sum((wk * sgn)[iu]))
        feats = pc + ps
        b = [xp.einsum('ij,ijd->id', W[k], rr) for k in range(4)]
        c = [xp.einsum('ij,ijd,ije->ide', W[k], rr, rr) for k in range(4)]
        for l in (1, 2):
            for k in range(4):
                for m in range(k + 1):
                    if l == 1:
                        G = b[m][:, None, :] - W[m][..., None] * rr
                        V = xp.sum(rr * G, -1)
                    else:
                        C = xp.einsum('ide,ije->ijd', c[m], rr)
                        c0 = xp.trace(c[m], axis1=1, axis2=2)
                        G = 2 * (C - c0[:, None, None] * rr / 2 - W[m][..., None] * rr * t[..., None] * 0.5)
                        V = xp.sum(rr * G, -1) / 2
                    feats.append(xp.sum(W[k] * V))
        return xp.stack(feats)

    def single(params, x):
        base, coeff = params["base"], params["coeff"]
        r_bohr = x.reshape(n, 2)
        d_bohr = r_bohr[:, None, :] - r_bohr[None, :, :]
        d_bohr = d_bohr - L * xp.round(d_bohr / L)
        r2 = xp.sum(d_bohr**2, -1)
        dist = xp.sqrt(r2 + xp.eye(n))
        def poly(coeffs):
            pw = dist[..., None] ** xp.arange(len(coeffs))
            return xp.where(dist < Lc, (dist - Lc) ** 3 * xp.sum(coeffs * pw, -1), 0.0)
        def ucoeff(free, gamma):
            a1 = (3 * Lc**2 * free[0] - gamma) / Lc**3
            return xp.concatenate([free[:1], xp.reshape(a1, (1,)), free[1:]])
        u = xp.where(same, poly(ucoeff(base[0:8], 1.0 / 3.0)), poly(ucoeff(base[8:16], 1.0)))
        J = xp.sum(u[iu])
        dp = d_bohr[iu]
        for s_i, gsh in enumerate(gshells):
            J = J + base[32 + s_i] * xp.sum(xp.cos(dp @ gsh.T))
        eta = xp.where(same, poly(base[16:24]), poly(base[24:32]))
        eta = xp.where(off, eta, 0.0)
        y = r_bohr / rs + xp.sum(eta[..., None] * (d_bohr / rs), 1)
        sign, logabs = 1.0, J
        for ys in (y[:up], y[up:]):
            ph = ys @ kh.T
            M = xp.concatenate([xp.ones((ys.shape[0], 1)), xp.cos(ph), xp.sin(ph)], 1)
            s_det, ld = xp.linalg.slogdet(M)
            sign, logabs = sign * s_det, logabs + ld
        F3, FE = spin3_ext(x, d_bohr, r2)
        ang = params["c3"] @ F3 + params["ext"] @ FE
        # periodic-field terms (rs units, no MIC)
        yr = r_bohr / rs
        dx = yr[:, None, :] - yr[None, :, :]
        tt = xp.sum(1 - xp.cos(kk * dx), -1) / kk**2
        sv = xp.sin(kk * dx) / kk
        terms = []
        for w in (0.48, 0.68, 0.95, 1.35):
            g = xp.exp(-tt / w**2) * off
            terms.append(0.5 * xp.sum(xp.where(same, g, 0.0)))
            terms.append(0.5 * xp.sum(xp.where(~same, g, 0.0)))
            f = g[..., None] * sv
            fp = xp.where(same[..., None], f, 0.0); fa = xp.where(~same[..., None], f, 0.0)
            Zp, Za = xp.sum(fp, 1), xp.sum(fa, 1)
            terms.append(xp.sum(Zp**2) - xp.sum(fp**2))
            terms.append(xp.sum(Za**2) - xp.sum(fa**2))
            terms.append(2.0 * xp.sum(Zp * Za))
        arg = coeff[:20] @ xp.stack(terms) + coeff[20] * ang + coeff[21]
        logabs = logabs + arg / (1.0 + (arg / 1.5) ** 6) ** (1.0 / 6.0)
        if "quad_t" in params and np.asarray(params["quad_t"]).size:
            z = params["quad_t"] @ angular30(x) + params["quad_off"]
            w = z / 2.0
            u_ = w / xp.sqrt(1.0 + w * w)
            # arcsinh(w) written export-safe: log(w+sqrt(w^2+1))
            logabs = logabs + 2.0 * (xp.log(w + xp.sqrt(w * w + 1.0)) + u_**3 / 6.0 + 0.175 * u_**5)
        return sign, logabs
    return single

def build(instance):
    import jax
    jax.config.update("jax_enable_x64", True)
    import jax.numpy as jnp
    return jax.vmap(make(instance, jnp), in_axes=(None, 0))

def numpy_batch(instance, params, x):
    single = make(instance, np)
    return np.asarray([single(params, row) for row in x]).T
