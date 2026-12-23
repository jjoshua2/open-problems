---
title: t-J pairing state: training by stochastic reconfiguration, sampler and local energy
kind: optimizer
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/509e2ba6f8de729100dad58f12b4cf7055c1ef42/qmbl-other-families/vmc_tj_stripe.py
licence: Apache-2.0
models: tJ
formulas: projected-dwave-pair-determinant, tj-hamiltonian-convention, stochastic-reconfiguration-step
tests: official logpsi-check and two verifier runs (PR 64); local energy equal to brute force on 8x8 by Claude 2026-12-23
experiments: V-103
added: 2026-12-23, Claude
---

**What it does:** one file with the 226-parameter pairing state, a JAX sampler that exchanges site occupations, the local energy over 128 bonds and the training loop with checkpoints.

**How to use it:** `python vmc_tj_stripe.py --instance F --out-dir D --steps 120`. For the verifier use `build_model` and `make_kernel`. `make_local_energy_fn(L, J)` takes any amplitude function, so it works for a new state too.

**Limits:**

- Square $L\times L$ periodic lattices, equal spins, no second-neighbour hopping. The stripe term has one period along the first axis.
- Every amplitude is a fresh determinant. The later state was trained with a faster cached-inverse sampler that is not in the repository.
