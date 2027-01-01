"""Timing only, from verifier 50ee1029 with the frozen #17 inputs under original/."""
import hashlib
import json
import os
from pathlib import Path
import sys
import time

import jax
import jax.numpy as jnp
import numpy as np

from qrec_verify import continuum as C, external, isolate, research
from qrec_verify.molecule import kinetic_methods


def check():
    inst = json.loads(Path("original/instance.json").read_text())
    assert research.fingerprint(inst) == "4b71c61a8c7426714c73e37a0c93aeb594ac861991230de770d44092e7ba8919"
    assert research.source_digest() == "c1117cc4556c0ef971a74cd15aa19d87a7aaa1cac1c232415f6e3dfaac3a8842"
    for name, digest in [
        ("state.py", "099ff14f1b44c4c5fcca61b3e2933afefecd9fdf116095de983b05d91ecf48e7"),
        ("params.npz", "21f4c287d6bdf9baf86444e39a98bd1eb57fba195dc0505646feafd689e7dd46"),
    ]:
        assert hashlib.sha256((Path("original") / name).read_bytes()).hexdigest() == digest
    assert isolate.enabled() and os.getenv("QMBL_CHILD_SANDBOX", "1") == "1"
    assert jax.config.jax_enable_x64 and jax.default_backend() == "cpu"
    return inst


def probe(st, cell, second):
    n, dim = cell.n, cell.dim
    A, Ainv = jnp.asarray(cell.A), jnp.asarray(np.linalg.inv(cell.A))
    moves = "one" if second else "all"
    method = kinetic_methods(st.model, second)[0]
    assert method == ("fdpsi" if second else "revrev")
    lp = C.logpsi_fn(st.model, st.variables)
    eloc = jax.jit(C.local_energy_parts_fn(st.model, st.variables, cell, cell.coulomb(), method))

    @jax.jit
    def move(key, x, la, step):
        k1, k2 = jax.random.split(key)
        y = C._wrap_positions(x + step * C._displacement(k1, x.shape, n, dim, moves), A, Ainv, n, dim)
        lb = jnp.real(lp(y))
        acc = jnp.log(jax.random.uniform(k2, la.shape)) < 2 * (lb - la)
        return jnp.where(acc[:, None], y, x), jnp.where(acc, lb, la), acc

    @jax.jit
    def run(key, x, la, step):
        def body(c, kk):
            x, la, a = move(kk, *c, step)
            return (x, la), a
        (x, la), a = jax.lax.scan(body, (x, la), jax.random.split(key, 50))
        return x, la, a.mean(0)

    keys = jax.random.split(jax.random.PRNGKey(17), 4)
    xs = (jax.random.uniform(keys[0], (256, n, dim)) @ A).reshape(256, -1)
    x = xs[:128]
    la = jnp.real(lp(x))
    step = (1.0 if second else 0.3) * float(np.mean(np.linalg.norm(cell.A, axis=1))) / n ** (1.0 / dim)
    jax.block_until_ready(run(keys[1], x, la, step))
    t = time.perf_counter()
    jax.block_until_ready(run(keys[2], x, la, step))
    move_s = (time.perf_counter() - t) / 50
    chunk = int(sys.argv[1])
    compiled = eloc.lower(jax.ShapeDtypeStruct((chunk, n * dim), jnp.float64)).compile()
    scratch = compiled.memory_analysis().temp_size_in_bytes
    print(json.dumps(dict(method=method, move_s=move_s, chunk=chunk, scratch_bytes_per_worker=scratch)))
    if scratch * 4 > 4 * 1024**3:
        raise MemoryError("reduce chunk for this timing host")
    xs = np.asarray(xs[:min(len(xs), 16 * chunk)])
    jax.block_until_ready(compiled(xs[:chunk]))
    t = time.perf_counter()
    _, reason, count = C._energy_batches(xs, compiled, chunk, 4, lambda: False)
    elapsed = time.perf_counter() - t
    assert reason is None and count == len(xs)
    energy_s = elapsed / count
    warm = 74000 if second else 2000
    hours = [(move_s * (int(warm * factor) + 512 * n) + energy_s * 65536) / 3600
             for factor in (1, 1.25)]
    return dict(moves=moves, method=method, seconds_per_move=move_s,
                seconds_per_row=energy_s, rows=count, projected_hours_at_1_and_1_25=hours)


if __name__ == "__main__":
    instance = check()
    state = external.load_state("jax:original/state.py:build", "original/params.npz", instance,
                                read_only=[str(Path("original").resolve())])
    print(json.dumps(dict(python=sys.version.split()[0], numpy=np.__version__, jax=jax.__version__,
                          affinity=sorted(os.sched_getaffinity(0)))))
    for second in (False, True):
        print(json.dumps(probe(state, C.cell_from_instance(instance), second)))
