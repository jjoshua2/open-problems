"""Score the frozen ADJUST arms on arbitrary physical configurations (unit-area coords).

Returns, per arm, arrays (lw, E): lw = 2 log|psi_arm| - 2 log|psi_native| (up to a constant), E = local energy
in uHa/e.  Built only from the archived ADJUST machinery (native JAX state, flow jets, frozen plan coefficients).
"""
import numpy as np, jax
jax.config.update('jax_enable_x64', True)
import jax.numpy as jnp
import adjust_features as af
import adjust_plan as ap
import cell_bank as cb
from cell_eval import ewald, state

KEYS = ['base', 'shape', 'shape_dual', 'eb', 'eb_dual', 'shape_solo']

class Scorer:
    def __init__(self, tri=False, r=50):
        self.tri, self.r = tri, r
        self.L = np.sqrt(26 * np.pi) * r
        st = state(tri, r, False)
        self.st = st
        def logf(z): return st(z)[1]
        g1 = jax.grad(logf)
        def obs(z):
            s, lg = st(z)
            g = g1(z)
            def body(i, acc):
                e = jnp.zeros(52).at[i].set(1.)
                _, hv = jax.jvp(g1, (z,), (e,))
                return acc + hv[i]
            T = -.5 * (jax.lax.fori_loop(0, 52, body, 0.) + g @ g)
            return s, lg, T, g
        self.obs = jax.jit(obs)
        D = {}
        for k in KEYS:
            if k in ('shape_solo', 'eb_solo'):
                from adjust_ablate import vectors
                b, mu = vectors()
                D[k] = (ap.adapt(b[k], tri, r), mu @ b[k] * np.sqrt(r / 50))
            else:
                a = ap.read('plan')['arms'][k]
                D[k] = (ap.adapt(a['b'], tri, r), a['offset'] * np.sqrt(r / 50))
        self.D = D
        self.ii, self.jj = np.triu_indices(108)

    def native(self, xu):
        """xu: (n,52) unit-area coords -> sign, log, E (uHa/e), grad (unit coords)."""
        S, LG, E, G = [], [], [], []
        for z in xu:
            s, lg, T, g = self.obs(jnp.asarray(z))
            V = ewald(np.asarray(z).reshape(1, 26, 2), self.tri)[0]
            S.append(float(s)); LG.append(float(lg)); E.append(1e6 * (float(T) / self.L**2 + V / self.L) / 26); G.append(np.asarray(g))
        return np.array(S), np.array(LG), np.array(E), np.array(G)

    def arms_from_rows(self, rows, shift=None):
        """rows: (n,106) = [E_native, V, x(52), grad(52)] as archived. shift: guide-native log (only shifts lw)."""
        tri, r = self.tri, self.r
        rows = np.asarray(rows)
        x, u = cb.positions(rows, 26)
        e = rows[:, 0]
        v = cb.vector(r, 16, 'old')
        Z = []
        for i in range(0, len(x), 32):
            a, b = cb.group(x[i:i+32], u[i:i+32], e[i:i+32], np.zeros(len(x[i:i+32])), tri, r, [16])
            Zg, l, h = b[0]
            Z.append(cb.cost(Zg, a, l, h, v))
        Z = np.vstack(Z)  # (n,2): [ld + 2 f_old, E_base]; shift=0 so lw relative to native
        F, Lc, H, w = [], [], [], []
        for i in range(0, len(x), 32):
            f, l, h, ww = af.block(x[i:i+32], u[i:i+32], tri, r)
            F.append(f); Lc.append(l); H.append(h[:, self.ii, self.jj]); w.append(ww)
        F = np.vstack(F); Lc = np.vstack(Lc); H = np.vstack(H); w = np.concatenate(w)
        out = {}
        for k, (b, c) in self.D.items():
            uu = F @ b - c
            lin = Lc @ b
            quad = H @ (b[self.ii] * b[self.jj] * np.where(self.ii == self.jj, 1., 2.))
            vv, g = ap.cap(uu)
            out[k] = np.column_stack([Z[:, 0] + 2 * vv, Z[:, 1] + g * (lin + g * quad)])
        out['_w'] = w
        out['_native_lw_base'] = Z
        return out

    def arms(self, xu):
        s, lg, E, G = self.native(xu)
        V = np.array([ewald(np.asarray(z).reshape(1, 26, 2), self.tri)[0] for z in xu])
        rows = np.column_stack([E, V, xu, G])
        return self.arms_from_rows(rows), dict(sign=s, log_native=lg, E_native=E)
