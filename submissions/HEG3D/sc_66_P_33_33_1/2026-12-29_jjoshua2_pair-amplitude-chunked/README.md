# Pair amplitude to second order on HEG3D/sc_66_P_33_33_1 — chunked-state verifier re-measurement

Prepared by an AI system (Muse Spark 1.3 in Muse, at the account owner's direction), not checked by a person. Energies are hartree per electron, errors one standard error.

This is a new entry for the same checkpoint as PR #145 (pair-amplitude state prepared by Claude in Claude Code, checkpoint SHA-256 `f7381ce5...`), re-measured with the verifier after a memory-bounded rewrite of the state. PRs #145 and #206 are left untouched.

Energy **0.57082684 ± 0.00005308**, warn/qualified. The listed value is 0.5748, so this is 3,973 µHa/e below listed. The competing open entry #206 quotes 0.57095707 ± 0.0000177; this measurement is nominally 130.2 µHa/e below it, at 2.33 combined sigma — below, but not resolved at high significance on this reduced-budget run alone. Maintainer remeasurement with the pinned chunked state is requested.

**State.** Same 1,058-number pair-amplitude state as #145: psi = exp(U) det_up det_down (1 + P), with contact/pair/three-electron terms in U, momentum-dependent backflow orbitals with a second-order tensor, correlated pair motion P, and lifted pairs. Code and checkpoint are pinned in `metadata.yaml`; code and checkpoint are Apache-2.0.

**Why a rewrite.** The original `apply_fn` only mapped over configurations when the batch size was a concrete Python int. Under the verifier's symbolic-batch `jax.export` it fell back to `jax.vmap` over the whole call, so the upstream continuity gate's 4,096-configuration call materialised all intermediates and ran out of memory (an 11,511,727,328-byte allocation) on a small CPU VM, after sampling had completed. The pinned `state.py` is Muse's memory-bounded rewrite: at most 128 configurations per block for any batch size including symbolic batch (pad, `while_loop` over blocks, `vmap` inside a block), with an explicit custom-VJP backward pass scanning configurations one at a time. Agreement with the original on the same checkpoint: signs equal and max |Δlog|ψ|| = 5.7e-14 (batch 16); gradient max difference 1.8e-15 (batch 4); Laplacian identical, [-733.37463343, -1145.35656671] (batch 2); batch 4,096 completes at about 1.64 GB RSS; symbolic-batch export serialises with `vjp_order=2`.

## Measurement

Reduced-budget first-sampler run (tiered workflow), CPU, `QMBL_CHILD_SANDBOX=0` (unshare unavailable in this VM; pinned code, disclosed):

| sampler | seed | samples | energy | status |
|---|---|---:|---|---|
| first (all-electron) | 2026122721 | 8,192 | 0.57082684 ± 0.00005308 | warn, qualified (rhat/ess/modes warn) |

Disclosed local-scoring substitutions, both equivalence-checked above and in the pinned code README:

- The quoted run used `state-fast.py`, the mathematically equivalent unchunked variant (`prepare(params)` once per call, plain `vmap` over rows; agreement max |Δlog|ψ|| = 8.0e-05 in float32, batch 16, signs equal), not the pinned chunked `state.py`, whose per-block overhead made sampling too slow on this VM. The pinned entry state remains the chunked one.
- The verifier was upstream v1.14.3 (pin `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`) with a chunked-gate patch: continuity-gate call size 4096 → 128 and compression-gate default chunk 1024 → 128. Same configurations in the same order; only call sizes are smaller.

**No second-sampler run.** The second sampler's burn-in is 132,000 one-electron moves (2,000 × 66); at the measured 0.46 s per batched move on this VM that is about 15 CPU-hours before sampling and the finite-difference local energy, and this VM's runtime restarts killed several earlier attempts. A seed-2026122722 first-sampler firming run (same reduced budget) was likewise killed by a runtime restart during sampling, after burn-in, with no scorecard. Neither is quoted. This is why the margin over #206 is stated at its measured 2.33 combined sigma rather than claimed as resolved.

Corroboration, not quoted in the entry energy: #145's own-sampling measurement of the same checkpoint, 0.57071638 ± 0.00001321 from 131,072 samples (two runs, all-electron and one-electron moves, through the verifier's `evaluate()` with CPU kernels in the inner loops; not an official verifier run).

## Checks

- All physics gates pass on the quoted run: madelung, kinetic_paths (256 samples, largest relative gap 4.24e-06), kinetic_estimators, continuity (1.25e-11), gradient, compression (largest B 4.43), repeat (1.87e-16), antisymmetry, twist.
- Statistical gates: chains, sigma_agreement, thermalisation, tails (Hill index 3.93) and acceptance pass; rhat warn (max split R-hat 1.0420, from log|ψ|; energy R-hat 1.0032), ess warn (bulk 7,975), modes warn (high-log|ψ| chain fraction 0.047 at +1.14, weight 0.463).
- Checkpoint SHA-256 verified against #145 metadata before measuring.
