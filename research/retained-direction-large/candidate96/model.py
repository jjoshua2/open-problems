"""Bond response plus signed quadratic in H acting on a projected pair state for tested lattice cells.
FP64, zero magnetization. For poorly conditioned hosts interpolate signed
amplitudes at opposite rank-one shifts. The same fixed polynomial in H acts
on both determinants. Never interpolate log amplitudes or local energies.
"""
import jax
import jax.numpy as jnp


def build(instance):
    if instance["model"] not in ("J1J2","Heisenberg") or instance["n_sites"] % 2:
        raise ValueError("wrong instance")
    n = int(instance["n_sites"]) // 2

    def one(p, x):
        f, K = p["f"], p["K"]
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        D, Fu, Fd = f[up][:, dn], f[up][:, up], f[dn][:, dn]
        lu, piv = jax.scipy.linalg.lu_factor(D)
        d = jnp.diagonal(lu)
        odd = jnp.sum(piv != jnp.arange(n)) + jnp.sum(d < 0) + jnp.sum(up)          # sign of the determinant and of the site order
        logabs = jnp.sum(jnp.log(jnp.abs(d)))
        B = jax.scipy.linalg.lu_solve((lu, piv), jnp.eye(n))
        # blocks M[a, b], rows down sites, columns up sites; -P is psi(exchanged) / psi
        X = Fd @ B
        M = jnp.stack([jnp.stack([X, f[dn][:, up] - X @ Fu]), jnp.stack([-B, B @ Fu])])
        P = M[0, 0] * M[1, 1] - M[0, 1] * M[1, 0]
        kk, kd, ku, xf = K[dn][:, up], K[dn][:, dn], K[up][:, up], x.astype(f.dtype)
        g = -0.5 * kk
        h = g * P                                                                   # off-diagonal terms of E_L, one per pair
        field = K @ xf
        E = jnp.sum(h) + 0.125 * xf @ field
        # W = sum_b h_b [E_L(x_b) - E_L(x)], written without dividing by P
        C = g * jnp.stack([jnp.stack([M[1, 1], -M[1, 0]]), jnp.stack([-M[0, 1], M[0, 0]])])
        Y = jnp.einsum("abqp,acqi->bcpi", C, M)                                     # the sums over pairs of bonds are traces
        Z = g.T @ P
        W = jnp.sum(Z * Z.T) - jnp.sum(Y * jnp.transpose(Y, (1, 0, 3, 2)))
        diag = -0.5 * (field[up][None, :] - field[dn][:, None] + 2 * kk)
        W = W + jnp.sum(g * (P * diag + 0.5 * (kd @ P + P @ ku) - 0.5 * kk))
        u = E - p["m"]
        v = W - p["w"]
        F = 1.0 - p["t"] * u + p["s"] * (v + u * u)
        T, mix = p["T"], p["mix"]
        response = -.5*jnp.sum(T[dn][:,up]*P) + .125 * xf @ (T @ xf)
        F = mix[0]*F + mix[1] + response + mix[2]*(v+u*u)
        odd = odd + (F < 0)
        sign = 1 - 2 * (odd % 2)
        log = logabs + jnp.log(jnp.abs(F))
        # Guard the intermediate host inverse, including nodes where F is ill-defined.
        near = (jnp.sum(h*h) > 1.e3) | (jnp.max(jnp.abs(B)) > 1.e5) | (~jnp.isfinite(log))
        return log, sign, near

    def shifted(p, x):
        up, dn = jnp.nonzero(x > 0, size=n)[0], jnp.nonzero(x < 0, size=n)[0]
        u, s, vt = jnp.linalg.svd(p["f"][up][:,dn], full_matrices=False)
        v = jnp.zeros(2*n, dtype=p["f"].dtype).at[up].set(u[:,-1]).at[dn].set(vt[-1])
        delta = jnp.maximum(0.00013, 12*s[-1]) * jnp.outer(v,v)
        a, sa, _ = one(dict(p, f=p["f"]+delta), x)
        b, sb, _ = one(dict(p, f=p["f"]-delta), x)
        m = jnp.maximum(a,b)
        y = (sa*jnp.exp(a-m) + sb*jnp.exp(b-m)) * .5
        return m + jnp.log(jnp.abs(y)), jnp.sign(y).astype(sa.dtype)

    def apply(p, x):
        log, sign, near = jax.vmap(one, in_axes=(None,0))(p,x)
        # Compact flags without a data-dependent shape. Do the two extra
        # factorizations and the SVD only for flagged rows.
        ids = jnp.nonzero(near, size=x.shape[0])[0]
        def correct(k, acc):
            i = ids[k]
            a, s = shifted(p,x[i])
            return acc[0].at[i].set(a), acc[1].at[i].set(s)
        log, sign = jax.lax.fori_loop(0, jnp.sum(near), correct, (log,sign))
        return log + 1j*jnp.pi*(sign < 0)

    def batched(p, x):
        # Bound dense contraction memory even in 4096-replica PT batches.
        nrows = x.shape[0]
        width = 64
        padded = jnp.concatenate([x, jnp.repeat(x[:1], width, axis=0)])
        def block(i, result):
            y = apply(p, jax.lax.dynamic_slice_in_dim(padded, width*i, width))
            return jax.lax.dynamic_update_slice_in_dim(result, y, width*i, axis=0)
        return jax.lax.fori_loop(0, (nrows+width-1)//width, block,
            jnp.zeros(nrows+width, dtype=jnp.complex128))[:nrows]

    return batched
