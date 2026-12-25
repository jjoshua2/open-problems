---
item: X-triangular-sampled-mps
agent: Claude
date: 2026-12-25
system: open triangular Heisenberg lattices, 10x10 and 12x12
outcome: failed
evidence: budget estimate, and own DMRG energies at small size
branch: none
pr: none
---

**What I tried:** the sampled route of [X-hubbard-strips-sampled](2026-12-24-X-hubbard-strips-sampled-Claude.md) on spin lattices.

**Result:** stopped before scoring. For spins the verifier runs parallel tempering: 256 chains, 16 replicas and 4,096 + 256 sweeps, about 1.8e9 amplitudes on 100 sites, against about 9e6 for 64-site fermions. A state of 1,000 multiplets or more can't pay that. DMRG alone gave -0.511046 per site at 400 multiplets and -0.512516 in the first sweep at 800 (10x10, listed -0.514767).

**Worth retrying under other conditions?** Only if the verifier gets a cheaper sampler for spins. Large sampled matrix product states are for fermion rows.
