"""Short paired timing control, warmed, interleaved and isolated at 64 chains.

Run from transfer/full after both screens. Reuse the exact same initial
NetKet state for each measured block. Never ask for a local energy.
"""
from pathlib import Path
import json
import time
import jax
jax.config.update('jax_enable_x64', True)
import netket as nk
import numpy as np
from qrec_verify import external as X, guided as G, hamiltonians as H, research as R, score as S


def compare():
    seed, chains, count = 319629311, 64, 64
    inst = json.loads(Path("../instances/Heisenberg/shuriken_96_P.json").read_text())
    state = X.load_state("c:host.so", "96/state.dat", inst, chunk=8192)
    try:
        sm = S.second_sampler(H.build(inst), inst, spin_chains=chains)
        v = nk.vqs.MCState(sm, model=state.model, variables=state.variables, sampler_seed=seed,
                           n_samples=chains*16, n_discard_per_chain=0, chunk_size=4096)

        def init():
            return G.GuidedBurn(v, "../checks/c-shuriken_96-70219-weights.npz", seed)

        def advance(q):
            if q is None:
                y = v.sample(chain_length=count, n_discard_per_chain=0)
                jax.block_until_ready(y)
                assert y.shape == (chains, count, 96)
            else:
                q.advance(count)
            jax.block_until_ready(v.sampler_state)

        advance(None)
        advance(init())
        start = v.sampler_state
        rows, ends = [], {}
        for arm in ("ordinary", "guided", "guided", "ordinary"):
            v.sampler_state = start
            q = init() if arm == "guided" else None
            jax.block_until_ready(start)
            t = time.perf_counter()
            advance(q)
            dt = time.perf_counter()-t
            end = np.asarray(v.sampler_state.σ)
            np.testing.assert_array_equal(ends.setdefault(arm, end.copy()), end)
            rows.append(dict(arm=arm, seconds=dt, changed=int(np.any(end!=np.asarray(start.σ),axis=1).sum())))
        a,b = [float(np.mean([r["seconds"]/count for r in rows if r["arm"]==arm]))
               for arm in ("ordinary", "guided")]
        return dict(seed=seed, chains=chains, sweeps=count, revision=R.source_digest(),
                    times=rows, seconds_ordinary=a, seconds_guided=b, repeated_endpoints=True,
                    projected_burn_speedup=4096*a/(4096*b+16*a))
    finally:
        state.close()


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
