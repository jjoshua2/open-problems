"""Warmed, synchronized burn microbenchmark. Run from transfer/full.

Use the pinned verifier on PYTHONPATH, single-threaded BLAS and the same
OpenMP settings as replay.sh. This never measures or selects an energy.
"""
import hashlib
import json
from pathlib import Path
import statistics
import time

import jax
jax.config.update("jax_enable_x64", True)
import flax.linen as nn
import netket as nk
import numpy as np
from qrec_verify import score as S, hamiltonians as H, external as X, guided as G

LENGTH = 8


def compare(n, cell, temper):
    inst = json.loads(Path(f"../instances/Heisenberg/{cell}_P.json").read_text())
    system = H.build(inst)
    sampler = S.spin_sampler(system, 256, 16) if temper else S.second_sampler(system, inst, spin_chains=1024)
    fn, *_ = X._c_host("host.so", f"{n}/state.dat")

    class Host(nn.Module):
        def __call__(self, x):
            return jax.pure_callback(lambda a: fn(np.array(a, dtype=np.int8)),
                                     jax.ShapeDtypeStruct((len(x),), np.complex128), x)

    seed = 245098 + n + int(temper)
    v = nk.vqs.MCState(sampler, model=Host(), variables={"params": {}},
                       sampler_seed=seed, n_samples=sampler.n_chains, n_discard_per_chain=0)

    def ordinary():
        drawn = v.sample(chain_length=LENGTH, n_discard_per_chain=0)
        assert drawn.shape == (sampler.n_chains, LENGTH, n)
        jax.block_until_ready(drawn)

    def new_guide():
        return G.GuidedBurn(v, f"../checks/c-{cell}-70219-weights.npz", seed)

    def guide(q):
        q.advance(LENGTH)
        jax.block_until_ready(v.sampler_state.σ)

    # Warm both code paths before timing. Reset the complete NetKet state,
    # including the RNG and beta permutation, before each measured interval.
    ordinary()
    guide(new_guide())
    start = v.sampler_state
    rows = []
    checks = {}
    for method in ("ordinary", "guide", "guide", "ordinary"):
        v.sampler_state = start
        q = new_guide() if method == "guide" else None
        jax.block_until_ready(v.sampler_state)
        t0 = time.perf_counter()
        if q is None:
            ordinary()
        else:
            guide(q)
        dt = time.perf_counter() - t0
        x, y = np.asarray(start.σ), np.asarray(v.sampler_state.σ)
        assert np.all(y.sum(axis=1) == 0) and x.shape == y.shape
        h = hashlib.sha256(y.tobytes()).hexdigest()
        assert checks.setdefault(method, h) == h
        rows.append(dict(method=method, seconds=dt, changed=int((y != x).any(axis=1).sum()),
                         end_sha256=h))
    a, b = [statistics.median(r["seconds"] / LENGTH for r in rows if r["method"] == method)
            for method in ("ordinary", "guide")]
    print(json.dumps(dict(sites=n, mode="PT" if temper else "plain", chains=sampler.n_chains,
                          replicas=16 if temper else 1, seed=seed, sweeps=LENGTH,
                          start_sha256=hashlib.sha256(np.asarray(start.σ).tobytes()).hexdigest(),
                          times=rows, ordinary_s=a, guide_s=b, steady_ratio=a/b,
                          projected_ratio=4096*a/(4096*b+G.EXTRA*a))), flush=True)


if __name__ == "__main__":
    for n, cell in [(64, "pyrochlore-2x2x4_64"), (96, "shuriken_96")]:
        for temper in (True, False):
            compare(n, cell, temper)
