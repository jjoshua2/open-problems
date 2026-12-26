"""Does an electron-gas state have kinks half a cell away, and how much kinetic energy do they hide?

usage: kink.py instance.json state.py:build params.npz [walkers=64] [steps=40] [pairs=4] [seed=1] [quick]
Needs the QMBL verifier on PYTHONPATH (qrec_verify) and QMBL_ISOLATE=0.

Terms that use the distance to the nearest image, r = |d - L round(d / L)|, without a cutoff, have a slope that jumps where the pair is half a cell apart.
The local energy -1/2 (lap psi)/psi is finite on both sides of such a plane and misses the delta function on it. The sampled energy is then too low, and may
even fall below the exact ground state. With J the jump of d log|psi| / d(position of electron i across the plane), the missed energy per electron is

    -1/2 * sum over j != i and planes of < delta(distance of the pair from the plane) J >,     averaged over |psi|^2 and i.

J comes from the gradient on both sides of the plane, with the smooth part taken out. The delta function is a window. The verifier's test of the two kinetic
energies sees the same thing, but its noise is a few hundred uHa per electron, so it lets smaller kinks pass.
"""
import json, os, sys, time
import numpy as np

os.environ.setdefault("QMBL_ISOLATE", "0")


def planes(A, nearest):
    """Vectors g with the kinks at |d.g| = 1/2: nearest image (borders of the Wigner-Seitz cell) or rounding of the cell coordinates."""
    if not nearest: return list(np.linalg.inv(A).T)
    dim = len(A); T = [np.array(m) @ A for m in np.ndindex(*(3,) * dim) for m in [np.array(m) - 1] if any(m) and tuple(m) > (0,) * dim]
    keep = [t for t in T if all(abs(t @ s) <= s @ s * (1 + 1e-9) for s in T)]          # vectors whose middle plane borders the cell
    return [t / (t @ t) for t in keep]


def reduce(d, A, nearest):
    d = d - np.round(d @ np.linalg.inv(A)) @ A
    if not nearest: return d
    S = np.array([(np.array(m) - 1) @ A for m in np.ndindex(*(3,) * len(A))]); c = d[..., None, :] - S; k = (c**2).sum(-1).argmin(-1)
    return np.take_along_axis(c, k[..., None, None], -2)[..., 0, :]


def measure(logabs, N, A, walkers=64, steps=40, pairs=4, seed=1, quick=False, log=print):
    """logabs: batch of positions (batch, N * dim) -> log|psi|. Returns (missed energy per electron, its error, rms jump, rms slope)."""
    import jax, jax.numpy as jnp
    dim = len(A); vol = abs(np.linalg.det(A)); a0 = (vol / N)**(1 / dim); rng = np.random.default_rng(seed); V = jax.jit(logabs)
    G = jax.jit(jax.grad(lambda x: logabs(x).sum())); x = rng.uniform(size=(walkers, N, dim)) @ A; v = np.asarray(V(x.reshape(walkers, -1))); h = 0.3 * a0 / N**.5
    def walk(n, x, v, h, tune):
        for t in range(n):
            y = x + h * rng.normal(size=x.shape); u = np.asarray(V(y.reshape(walkers, -1))); ok = (np.log(rng.uniform(size=walkers)) < 2 * (u - v)) & np.isfinite(u)
            x = np.where(ok[:, None, None], y, x); v = np.where(ok, u, v); h *= np.exp(0.2 * (ok.mean() - 0.4)) if tune else 1
        return x, v, h
    x, v, h = walk(60 if quick else 40 * int(N**.5) + 200, x, v, h, True); square = np.allclose(A @ A.T, np.diag(np.diag(A @ A.T))); sets = [False] if square else [False, True]; out = {}
    def grad(z, i, n):
        g = np.concatenate([np.asarray(G(jnp.asarray(z[k:k + walkers].reshape(len(z[k:k + walkers]), -1)))) for k in range(0, len(z), walkers)]).reshape(len(z), N, dim)
        return (g[np.arange(len(z)), i] * n).sum(-1)
    def jump(y, i, j, g, sign):                                        # electron i is moved onto the plane, then the slope across it on both sides at two distances
        d = reduce(y[np.arange(len(y)), i] - y[np.arange(len(y)), j], A, near); n = g / np.linalg.norm(g) * sign[:, None]; d = d + ((.5 - np.abs(d @ g)) / np.linalg.norm(g))[:, None] * n; s = []
        for e in (1e-7 * a0, 2e-7 * a0):
            two = []
            for side in (-1, 1): z = y.copy(); z[np.arange(len(y)), i] = y[np.arange(len(y)), j] + d + side * e * n; two.append(grad(z, i, n))
            s.append(two[1] - two[0])
        return 2 * s[0] - s[1], two[0]
    for near in sets:
        E, Js, Ss = [], [], []; P = planes(A, near)
        for t in range(1 if quick else steps):
            if not quick: x, v, h = walk(max(4, int(N**.5)), x, v, h, False)
            e = np.zeros(walkers)
            for g in P:
                w = 0.5 if quick else 0.05                             # half width of the window in units of the distance between the planes
                for _ in range(pairs):
                    i = rng.integers(N, size=walkers); j = (i + rng.integers(1, N, size=walkers)) % N; p = reduce(x[np.arange(walkers), i] - x[np.arange(walkers), j], A, near) @ g
                    k = np.nonzero(.5 - np.abs(p) < w)[0]
                    if len(k) == 0: continue
                    J, S = jump(x[k], i[k], j[k], g, np.where(p[k] < 0, -1., 1.)); J = np.where(np.isfinite(J), J, 0); Js += list(J); Ss += list(S); e[k] += -.5 * (N - 1) * J / (2 * w / np.linalg.norm(g)) / pairs
            E.append(e)
        E = np.array(E); Js, Ss = np.array(Js), np.array(Ss); out[near] = (E.mean(), E.mean(0).std(ddof=1) / walkers**.5, np.sqrt((Js**2).mean()), np.sqrt((Ss[np.isfinite(Ss)]**2).mean()))
    best = max(out.values(), key=lambda r: abs(r[2])); return best


def main():
    import jax; jax.config.update("jax_enable_x64", True)
    from qrec_verify.continuum import cell_from_instance, logpsi_fn
    from qrec_verify.external import load_state
    opt = dict(a.split("=") for a in sys.argv[4:] if "=" in a); inst = json.load(open(sys.argv[1])); cell = cell_from_instance(inst); st = load_state("jax:" + sys.argv[2], sys.argv[3], inst)
    import jax.numpy as jnp; f = logpsi_fn(st.model, st.variables); t = time.time(); quick = "quick" in sys.argv
    dim = len(cell.A); note = ""
    try: f(jnp.asarray(np.random.default_rng(0).uniform(size=(2, cell.n)) @ np.eye(cell.n, cell.n * dim) + np.arange(cell.n * dim) * .37))
    except Exception as err:                                           # some states expect (batch, N, dim); the verifier passes (batch, N * dim)
        note = f"; THE VERIFIER CAN'T CALL THIS STATE ({type(err).__name__}: it passes positions as (batch, N * {dim}))"
        from qrec_verify.continuum import as_logpsi
        apply, tree = st.model.apply_fn, st.variables["params"]["tree"]; f = lambda x: as_logpsi(apply(tree, x.reshape(-1, cell.n, dim)))
    e, s, j, g = measure(lambda x: jnp.real(f(x)), cell.n, np.asarray(cell.A), quick=quick, **{k: int(v) for k, v in opt.items()})
    print(f"{inst['instance_id']}: jump of the slope {j:.1e} (slope {g:.1e}), {'smooth' if j < 3e-6 * g else 'KINK'}; kinetic energy missed {e * 1e6:.2f} +- {s * 1e6:.2f} uHa per electron{' (rough)' if quick else ''}, {time.time() - t:.0f} s{note}")


if __name__ == "__main__": main()
