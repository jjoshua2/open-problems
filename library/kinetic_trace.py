"""Memory-bounded kinetic checks for reviewed, real-valued HEG fixtures only.

A diagnostic uses the actual submitted function and research-stable's comparison
tolerances. It does not participate in a measurement or change any scorecard.
"""
import hashlib
import inspect
import json
import types

import numpy as np


# Direct access to the JAX function is needed for forward differentiation.
# Restrict that access to the exact source text reviewed for this audit.
SIMPLE = {
    40: "2c6861fbdba797b4205c5ad9f99cd47a7262aeba0402746113247c0dfc08ebac",
    130: "df7b877f6787e29c86532e3ef37ddf3ce714df1e2b68bcd2a3e05a96d12e5f84",
    139: "f3f816375fb4c24bfc4ed3ca7e140bbce26644dad3edd16e36aad8b0333f7ea7",
    48: "9a939c6dd810360647ed2c2132af3f346f04637232ea13e07af1aa17faacb245",
    74: "c743cfee6b3b9ed52ddc8f0f7bc947d318b06627104ff299f4bc1127a18498dd",
    141: "97c9fdfdbc310fff0831c8d60ba04795fe08ec590158a0bb20442e6afd15bf08",
    358: "782f23636b4d422a021411fd17e5046c2988fcd2bfbbf107bf27494247e7ad7f",
}
FLOW = dict.fromkeys((63, 93, 96, 98, 114, 115, 116, 151, 152, 158, 336),
                     "00a7fc399797fce6a158707eb183e38daa25c875ba3ece632f0379bd3dffe15a")
PINS = {**SIMPLE, **FLOW}


def reviewed_build(number, source):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != PINS.get(number):
        raise ValueError("No reviewed directional derivative fixture for this source")
    # Compile the exact bytes we just matched, ignoring any nearby bytecode.
    module = types.ModuleType("archived_heg_state")
    exec(compile(raw, str(source), "exec"), module.__dict__)
    return module.build


def direct(apply, params, x):
    import jax
    import jax.numpy as jnp

    def logabs(q):
        return apply(params, q)[1]

    @jax.jit
    def column(q, u):
        def first(y):
            return jax.jvp(logabs, (y,), (u,))[1]
        grad, diag = jax.jvp(first, (q,), (u,))
        return -0.5 * (diag + grad**2)

    # Each row is a separate wavefunction evaluation. Sum one axis at a time.
    q = jnp.asarray(x)
    return np.sum([np.asarray(column(q, jnp.broadcast_to(e, q.shape))) for e in np.eye(x.shape[1])], axis=0)


def inverse_flow(apply, params, x):
    """Differentiate a fixed inverse map implicitly, using one matrix solve per position."""
    import jax
    import jax.numpy as jnp

    # These closure names are specific to the reviewed source at FLOW.
    env = inspect.getclosurevars(apply).nonlocals
    recover, length = env["recover"], env["L"]
    forward = inspect.getclosurevars(recover.jvp).nonlocals["forward"]

    def evaluate_at(weights, y, q):
        # Expose the recovered coordinates as an explicit argument. All other
        # terms, including the radial term in y, stay in the original function.
        cells = tuple(types.CellType(lambda _: q) if name == "recover" else cell
                      for name, cell in zip(apply.__code__.co_freevars, apply.__closure__))
        at = types.FunctionType(apply.__code__, apply.__globals__, closure=cells)
        return at(weights, y[None, :])[1][0]

    @jax.jit
    def setup(weights, y):
        q = recover(y / length)
        f, df = jax.linearize(forward, q)
        jac = jax.lax.map(df, jnp.eye(y.size, dtype=y.dtype)).T
        return q, f - y / length, jac, evaluate_at(weights, y, q)

    @jax.jit
    def contribution(weights, y, q, inverse, e):
        # F(q(t)) = (y + t e) / L. Differentiate twice to obtain q' and q''.
        u = (inverse @ e) / length
        def df(z):
            return jax.jvp(forward, (z,), (u,))[1]
        v = -(inverse @ jax.jvp(df, (q,), (u,))[1])

        def lp(t):
            return evaluate_at(weights, y + t * e, q + t * u + 0.5 * t * t * v)
        def grad(t):
            return jax.jvp(lp, (t,), (jnp.array(1.),))[1]
        g, h = jax.jvp(grad, (jnp.array(0.),), (jnp.array(1.),))
        return -0.5 * (h + g * g)

    primal = jax.jit(lambda p, y: apply(p, y)[1])
    totals = []
    for y in x:
        q, residual, jac, logabs = setup(params, jnp.asarray(y))
        if not np.isfinite(residual).all() or np.max(np.abs(residual)) > 1e-12:
            raise ValueError("Flow did not invert to the requested precision")
        np.testing.assert_allclose(logabs, primal(params, y[None, :])[0], rtol=0, atol=1e-9)
        inverse = np.linalg.inv(np.asarray(jac))
        axes = np.eye(len(y))
        np.testing.assert_allclose(inverse @ np.asarray(jac), axes, rtol=0, atol=1e-10)
        totals.append(sum(float(contribution(params, y, q, inverse, e)) for e in axes))
    return np.asarray(totals)


def check(number, cache, arrays, project):
    import jax
    import jax.numpy as jnp
    import sys
    jax.config.update("jax_enable_x64", True)
    sys.path.insert(0, str(project / "verifier"))
    from qrec_verify.compare import compare

    build = reviewed_build(number, cache / "state.py")
    apply = build(json.loads((cache / "instance.json").read_text()))
    with np.load(cache / "params.npz", allow_pickle=False) as z:
        params = {k: jnp.asarray(v) for k, v in z.items()}
    method = inverse_flow if number in FLOW else direct
    energy = method(apply, params, arrays["x"])
    sign, logabs = jax.jit(apply)(params, jnp.asarray(arrays["x"]))
    if not np.all(np.abs(np.asarray(sign)) == 1):
        raise ValueError("Expected a nonzero real sign")
    ref = dict(logpsi=np.asarray(logabs) + 1j * np.angle(np.asarray(sign) + 0j), kinetic=energy)
    result = compare(ref, {k: arrays[k] for k in ref}, atol=1e-7, rtol=1e-7)
    result.update(method=method.__name__, diagnostic_only=True, reference_kinetic=energy.tolist())
    return result
