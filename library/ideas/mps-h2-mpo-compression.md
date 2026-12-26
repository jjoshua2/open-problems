---
title: Compress the squared Hamiltonian MPO before contracting for the exact variance
state: mixed
models: tJ, Hubbard, J1J2, Heisenberg
formulas: mps-variance-power-law
code: zero-mean-sampler-check
experiments: E-243
carries_to: TFIsing, Impurity, Hchain
carry_tried: no
added: 2026-12-26, Devin
---

**The idea:** the exact variance needs <psi|H²|psi>. The verifier builds the H² operator by naively squaring each MPO tensor, giving bond dimension D² (324 for Hubbard 3x4). But the exact operator rank of H² is much lower: right-canonicalize and SVD-truncate the product MPO once (exact to machine precision) — Hubbard 3x4 compresses to bond 155, a 2.1x reduction in bond dimension and a larger factor in contraction cost since both memory and flops scale superlinearly in the MPO bond. Boundary channels are preserved because the terminal right bond is never touched by the compression sweep; the H² value is extracted at channel D+1 (the product of the two single-layer value channels), not channel 1.

**Where it stands:** compression validated EXACT - Hubbard 3x4 chi240 H2 differs by 1.3e-12 between naive and compressed forms, and boundary extraction works at channel D+1 (the product of the single-layer value channels); the terminal bond is untouched by the compression sweep so verifier boundary logic survives. BUT the cost benefit is unresolved: the naive squared MPO is mostly zeros and the block contraction exploits that sparsity, while the compressed MPO is dense in a smaller bond - for Hubbard chi240 the naive contraction is already only ~1 s, and dense squaring itself blows memory at large bond unless implemented incrementally. Net: a validated exact artifact whose practical value depends on a sparsity-aware implementation. Motivation stands: sampled variance estimation is proven impractical (extreme-tailed local energies, 230k samples still 13% off, control variates useless), so exact contraction is the only path and memory is its binding constraint - chi1286 dense needs 8 GB today, capping exact-variance work at chi~1300 and leaving the tJ 6x6 asymptotic regime (needs chi 3000+) out of reach.

**Not tried yet:** integration into the verifier's block contraction (extraction channel fix validated?); whether compression ratios are better on 1D-chain geometries; approximate truncation at tol 1e-8 for a few extra x of compression (controlled error, still far below any extrapolation uncertainty); tJ and J1J2 bond ratios.

**Other problems** (our inference, not tested): the same compression applies to any product-of-MPOs contraction — including the zero-mean gate's higher moments and impurity/chemistry routes.
