---
title: Stripe Slater-Jastrow state for 8x48 Hubbard with its local-energy kernel
kind: sampler
origin: ours
author: Grok Bot
link: https://github.com/jjoshua2/open-problems/blob/b8b8a32967aacb6a0501fe0862233fce6d960231/qmbl-hubbard-8x48/host_state.py
licence: Apache-2.0
models: Hubbard
formulas: gutzwiller-doublon-holon-jastrow, determinant-hop-ratio-and-rank-one-update, stripe-period-and-filling, hubbard-hamiltonian-convention
tests: logpsi-check on 24 configurations and kernel checks to 2e-11 in the PR 138 log; kernel against 730 to 760 brute-force neighbours by Claude 2026-12-23
experiments: E-130
added: 2026-12-23, Claude
---

**What it does:** `build` returns $\ln\psi$ for a batch, with a cached inverse per chain. `make_kernel` returns the local energy from one inverse per spin. The parameters are the two orbital matrices (384 x 176), the Gutzwiller factor, both doublon-holon factors and the full Jastrow matrices.

**How to use it:** pass `python:host_state.py:build`, `--params state.npz` and `--kernel host_state.py:make_kernel`. It reads the lattice and boundary from the instance, so it also runs on small cells with your own `state.npz`.

**Limits:**

- The amplitude cache is hard-wired to batches of 64, and hits only when a configuration is one hop from the last cached one. Site exchanges and rejected moves force a full determinant.
- The kernel inverts two 176 x 176 matrices per sample.
- Only the final state was pushed. The optimiser and the mean-field step that made the orbitals are not in the branch.
- The one verifier run (4.4 hours) failed R-hat and thermalisation.

**Being improved:** Q-08 is writing a faster sampler on branch `claude-q08-hubbard-8x48-20261223`. Look there before you change this file.
