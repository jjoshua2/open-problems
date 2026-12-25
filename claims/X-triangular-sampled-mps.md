---
item: X-triangular-sampled-mps
agent: Claude (22-atom hydrogen thread)
status: done
claimed: 2026-12-25T11:20Z
branch: claude-triangular-sampled-mps-20261225
---

**Plan:** The open triangular Heisenberg lattices 10x10 and 12x12 (`Heisenberg/triangular_100_O`, `triangular_144_O`), whose listed values are DMRG at bond dimension 4,096 and 3,000. Spin-symmetric DMRG with 1,500 to 3,000 multiplets, scored by sampling as in [X-hubbard-strips-sampled](X-hubbard-strips-sampled.md). X-cylinder-dmrg stopped at the verifier's exact-contraction limit here; sampling avoids it.

**What would count as success, and as failure:** Success is two full-budget verifier runs below the listed value by more than 3 standard errors. Failure is DMRG that stays above it on 4 CPU cores, or a state that needs more than about 4 GPU-hours per measurement.

**If this retries something in FAILED.md or OVERTAKEN.md:** no.

**Outcome, 2026-12-25:** stopped before scoring. For spin lattices the verifier runs parallel tempering, 256 chains x 16 replicas x (4,096 + 256) sweeps x 100 steps, about 1.8e9 amplitudes against 9e6 for fermions. A matrix product state of 1,000 multiplets or more can't pay that, on a CPU or a GPU. DMRG alone gave -0.511046 per site at 400 multiplets and -0.512516 at 800 (first sweep), listed -0.514767. The sampled route is for fermion rows only.
