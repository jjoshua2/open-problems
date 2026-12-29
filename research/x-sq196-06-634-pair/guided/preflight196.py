"""Full-width warm-up timing on square 196. No energy is measured or selected.

Run from transfer/entry with the analysis verifier on PYTHONPATH and the
frozen square.so and square.dat rebuilt per native.py.
"""
import json
from pathlib import Path
import time
import jax
jax.config.update("jax_enable_x64", True)
import netket as nk
import numpy as np
from qrec_verify import external as X, guided as G, hamiltonians as H, research as R, score as S


def run():
    seed = 9411829
    inst = json.loads(Path("instance.json").read_text())
    system = H.build(inst)
    sm = S.spin_sampler(system, 256, 16)
    state = X.load_state("c:square.so", "square.dat", inst, chunk=8192)
    try:
        v = nk.vqs.MCState(sm, model=state.model, variables=state.variables, sampler_seed=seed,
                           n_samples=4096, n_discard_per_chain=0, chunk_size=4096)
        q = G.GuidedBurn(v, "state.npz", seed)
        assert q.k == 4096 and q.n == 196
        guide = []
        q.advance(4)
        for _ in range(3):
            t = time.perf_counter()
            q.advance(4)
            jax.block_until_ready(v.sampler_state.σ)
            guide.append((time.perf_counter()-t)/4)
        x = np.array(v.sampler_state.σ, dtype=np.int8)
        ref = state.host(x)
        assert np.isfinite(ref).all()
        kernel = []
        for _ in range(5):
            t = time.perf_counter()
            lp = state.host(x)
            kernel.append(time.perf_counter()-t)
            np.testing.assert_array_equal(lp, ref)
        ordinary = []
        for _ in range(3):
            t = time.perf_counter()
            draws = v.sample(chain_length=1, n_discard_per_chain=0)
            jax.block_until_ready(draws)
            ordinary.append(time.perf_counter()-t)
            assert draws.shape == (256, 1, 196) and np.all(np.array(draws).sum(axis=-1)==0)
        a = np.mean(ordinary[1:])
        b = np.median(guide)
        rate = 4096 / np.median(kernel)
        burn = (4096*b + G.EXTRA*a)/3600
        energy = int(system.hamiltonian.max_conn_size) * 65536
        return dict(seed=seed, revision=R.source_digest(), host_sha256=R.file_digest("square.so"),
                    params_sha256=R.file_digest("square.dat"), guided=q.report,
                    guide_seconds_per_sweep=guide, ordinary_cold_s=ordinary[0],
                    ordinary_seconds_per_sweep=ordinary[1:], seconds_per_host_batch=kernel,
                    rows_per_second=rate, projected_ordinary_burn_h=4096*a/3600,
                    projected_guided_burn_h=burn, projected_burn_speedup=4096*a/(3600*burn),
                    projected_production_moves_h=a*256/3600, padded_energy_rows=energy,
                    projected_energy_h=energy/rate/3600,
                    projected_first_score_h=burn+(a*256+energy/rate)/3600)
    finally:
        state.close()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    print(json.dumps(run(), indent=2, allow_nan=False))
