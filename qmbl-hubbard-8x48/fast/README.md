# Fast evaluation of the 8x48 stripe state (index item Q-08)

Same wave function and same `../state.npz` as pull request #138. Only the cost changes.

| File | What it is |
|---|---|
| `sampler.c` | Stand-alone sampler with the verifier's two samplers' moves. 64 chains x 2,304 sweeps take about 20 s on 4 cores. |
| `host_state.py` | Drop-in state and local-energy kernel for `op_verify.py` (numba). |
| `test_host_state.py` | Checks `host_state.py` against the original, driven like the verifier's sampler. |
| `export.py` | Writes `state.npz` as the raw files that `sampler.c` reads. |
| `score_burnin.py` | `op_verify.py` with NetKet's burn-in fix applied, see below. |

## Sampler

    gcc -O3 -march=native -ffast-math -fopenmp sampler.c -o sampler -lm
    python export.py ../state.npz params/
    ./sampler params out 64 256 2048 1 0.25 1 <seed> rand

Arguments: parameter folder, output prefix, chains, burn-in sweeps, steps, sweeps per step, site-exchange probability,
hop distance (1 or 2), seed, start (`rand` or a file of int8 configurations, 768 per chain, down spins first).
The verifier's second sampler is `128 256 1024 1 0.5 2`.

- `out.f64`: four doubles per step and chain (local energy, log|psi|, doublons, Jastrow part), step-major. It is flushed every 32 steps.
- `out.occ`: the chains' configurations every 32 steps. The last block is a valid start file, so a killed run can be resumed.

**Reuse for another state (backflow, other orbitals):** the rank-1 update holds for fixed orbitals only. Backflow changes
many rows per move, so take the chain, move, Jastrow and output code and replace `apply` and the determinant ratio.

## Burn-in is skipped by NetKet 3.22.4

`MCState.sample(n_discard_per_chain=k)` ignores `k` when the state was built with `n_discard_per_chain=0`, as the verifier
builds it. The scorer's 256 burn-in sweeps become 1. NetKet 3.23.0 has the fix. The energy of this state needs about
32 sweeps from a random start to settle, and reads too low until then.
