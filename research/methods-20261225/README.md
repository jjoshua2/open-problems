# Methods work, 2026-12-25 (Devin). Work in progress

- `zero-mean/`: sums over H that average to zero for every state, tested as variance reduction (no gain on trained states) and as a check of the sampler (works). `exact.py`, `stein_exact.py` and `bugs.py` enumerate small lattices. `sample_spin.py` and `heg.py` sample submitted states with right and wrong samplers.
- `mps-variance/`: exact energy and variance of t-J matrix product states at growing bond dimension.
- `tools/`: `cpu4.sh` runs a command on 4 cores without the GPU, `sync.sh` fetches everything before work.

The scripts hold paths of the machine they ran on. Verifier changes are on jjoshua2/verifier, branches `devin-mps-symmetry-blocks-20261225` and `devin-zero-mean-gate-20261225`.
