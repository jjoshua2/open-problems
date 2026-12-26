---
title: exact-MPS verification is hundreds of times cheaper than the dense cost model suggests
state: works
models: tJ, Hubbard, J1J2, Heisenberg, TFIsing
formulas: variance-power-extrapolation
code: verifier-mps-symmetry-blocks
experiments: E-241
carries_to: Hubbard, J1J2, Heisenberg, TFIsing
carry_tried: yes
added: 2026-12-26, Devin
---

**The idea:** measure the verification cost of exported lattice MPS states with the symmetry-block contraction (research-stable 2.x includes it, file-identical to verifier PR #14) instead of the dense fall-back cost model, and size production chi targets to the block cost, not the dense one.

**Where it stands:** measured on the tJ 6x8 chi1000 production state (dense bond 3212 after Sz expansion): the full `verify.py pair` energy contraction costs **2.95 Tflop / 1.4 GB and finishes in about a minute per measurement** where the dense cost model predicted ~1600 Tflop and hours — a ~550x reduction. Exact variance (layers=2) costs roughly 10-20x the energy contraction at fixed chi, so exact H2 measurements are now practical well past dense chi 3000. The block contraction is exact (skips only exact zeros); energies reproduce to machine precision. Consequence for production planning: **verification cost stopped being the binding constraint for exact-MPS lattice entries — production cost is.** The pre-blocks "verification ceiling" reasoning in exact-mps-production-economics (E-241 era) is obsolete for the research line; the upstream QMBL scorer is unchanged though, so official measurement cost is still the maintainer's constraint.

**Not tried yet:** cost scaling map chi x sites x local-dimension for the block contraction (only isolated points measured); whether the H2 layers=2 contraction benefits equally from blocks at production chi (the squared operator has different sparsity); the mps-h2-mpo-compression idea is exactly complementary if H2 cost ever binds again.

**Other problems** (our inference, not tested): every planned exact-MPS entry on J1J2, Heisenberg, TFIsing, Hubbard rows can target chi 2000-4000 dense exports now; agents sizing production to "what fits verification" should resize to "what converges".
