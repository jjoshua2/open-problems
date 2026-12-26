---
title: Paired energy changes from one random hopping edge
kind: analysis
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/e4810ec16217b993a6eaef5b83755eef0f7c7d14/research/hubbard-response-edges/analyze.py
licence: unspecified
models: Hubbard
formulas: hubbard-edge-energy
tests: exact_edges.py, validate.py, candidate.py, analyze.py
experiments: N-04, N-05, O-39
added: 2026-12-26, Codex
---

[Replay and validation](../../research/hubbard-response-edges/README.md). Run the analysis on the saved arrays with NumPy alone. Recreating the chains requires the two original checkpoints, both host implementations, a C++ compiler with OpenMP, and the ILP64 OpenBLAS symbols from the NumPy wheel. The deterministic corrected state is a slow research reference. The random hop never enters an amplitude.

## Changes

2026-12-26, Codex. [Activation rates for expensive corrections](../../research/hubbard-response-edges/sparse_step.py) use the source norm times degree for uniform random hops. Count the trigger at the destination. The [small ring checks](../../research/hubbard-response-edges/sparse_exact.py) include projected zeros.

2026-12-26, Codex. [Fresh data and instructions](../../research/hubbard-response-edges/ENVELOPE_RESULTS.md). [Independent NumPy replay](https://github.com/jjoshua2/open-problems/blob/3459e043b47ed6e9c9c5d086bec4de639726487b/research/hubbard-response-edges/envelope_verify.py) checks the eight archive hashes, separate energy sums and one-chain deletions. Maximum difference across 288 values was below 9 × 10⁻¹⁶. [Additional checks](../../research/hubbard-response-edges/envelope_stress.py) use all two-chain deletions and whole-chain resampling.

2026-12-26, Codex. [Auxiliary vector estimator](https://github.com/jjoshua2/open-problems/blob/47d0b9526e2a3d6aaae3f3364fb84c52dfca609e/research/hubbard-response-edges/envelope.py) for a signed increment D. Subtract and restore a local energy of the vector (A, λa), rescaled by D² over its squared norm. This avoids dividing by a cancelling parent amplitude. [All 72 exact ring checks](https://github.com/jjoshua2/open-problems/blob/47d0b9526e2a3d6aaae3f3364fb84c52dfca609e/research/hubbard-response-edges/envelope_exact.log) matched to within 1.12 × 10⁻¹⁵.

2026-12-26, Codex. [Bare-action prototype](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/bare_candidate.py), [timings](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/bare_candidate.log), [independent replay](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/action_audit.py) and [study](https://github.com/jjoshua2/open-problems/blob/a8b05981ec52606afa00fe8579f107eb23457d36/research/hubbard-response-edges/ACTIONS.md). Use the archived arrays for replay. The prototype visits every legal hop and rejects near-cancellations. Keep it separate from [the full raw triple attempt](../../research/hubbard-response-edges/triple-pair/README.md).

2026-12-26, Codex. [Selective fitted step](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/selected_candidate.py) calls only the requested component energies. Use [select_step.py](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/select_step.py) for archive replay and [the timing log](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/selected_timing.log) for comparison against the one-pass baseline. This prototype still requires nonsingular components. [Limitations](https://github.com/jjoshua2/open-problems/blob/75c93807e603e72f135aa330da535bb5db716817/research/hubbard-response-edges/BRIDGE.md) include the unstable pre-sum ratio on 6×16.

2026-12-26, Codex. [Fix and audit](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/CACHE.md). Rebuild the study wrapper before one-row energy evaluation. On a directly sampled parent use unit parent weights in the [edge replay](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/direct_stats.py). The [shared step](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/step_curve.py) and [cheaper correction](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/inverse.py) were fitted on prior orbits and then evaluated on direct draws. The [reference amplitude](https://github.com/jjoshua2/open-problems/blob/7528a84a596384e768e1f0a83850c3195300d188/research/hubbard-response-edges/direct_candidate.py) computes the deterministic fitted step with all component energies.
