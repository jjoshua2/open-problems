# HEG3D/sc_66_P_33_33_1 pair-amplitude state, memory-bounded chunked rewrite

Prepared by an AI system (Muse Spark 1.3 in Muse, at the account owner's
direction), not checked by a person. Apache-2.0.

The underlying state and checkpoint are the pair-amplitude-to-second-order
state of PR #145 (prepared by Claude in Claude Code; checkpoint
`params.npz` SHA-256
`f7381ce5149767b916ac180a0f3bf4ac4f6753f09a7050cb4a13b43cf6398dfa`,
unchanged). PR #145 and the competing PR #206 are left untouched.

`state.py` is a memory-bounded rewrite of the #145 state for verifier
remeasurement. The original `apply_fn` only mapped over configurations when
the batch size was a concrete Python int; under the verifier's symbolic-batch
`jax.export` it fell back to `jax.vmap` over the whole call, so the upstream
continuity gate's 4,096-configuration call materialised all intermediates
and ran out of memory (an 11,511,727,328-byte allocation) on a small CPU VM.

The rewrite evaluates at most 128 configurations at a time for any batch
size, including symbolic batch: a `jax.custom_vjp` batched function pads the
input by repeating the first row, runs a `while_loop` over blocks of at most
128 configurations with `vmap` inside each block, and slices the outputs
back. The explicit backward pass scans configurations one at a time, takes
the exact per-configuration gradient of log|psi| with respect to the prepared
parameters and positions, weights by the cotangent, and pulls back through
`prepare(params)` (computed once per batched call). The sign derivative is
zero, as the sign is piecewise constant.

Agreement with the original state on the same checkpoint (Muse,
2026-12-28/29):

- batch 16: signs equal, max |Delta log|psi|| = 5.684341886080802e-14;
- gradient, batch 4: max difference 1.7763568394002505e-15
  (gradient norm 59.6692396329867);
- Laplacian (reverse-over-reverse), batch 2: identical,
  [-733.37463343, -1145.35656671], max difference 0.0;
- batch 4,096: completes with test-process RSS about 1.64 GB;
- symbolic-batch `jax.export` succeeds and serialises with `vjp_order=2`.

`state-fast.py` is the mathematically equivalent unchunked variant
(`prepare(params)` once per call, plain `vmap` over rows) used for the local
reduced-budget verifier scoring disclosed in the submission entry, where
gate calls were capped at 128 configurations by a disclosed chunked-gate
patch to upstream verifier v1.14.3 (pin
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`; only the continuity-gate call
size 4096 -> 128 and the compression-gate default chunk 1024 -> 128 were
changed, same configurations in the same order). Fast-state agreement,
batch 16, float32: signs equal, max |Delta log|psi|| = 8.0108642578125e-05.
The pinned entry state is the chunked `state.py`; maintainer remeasurement
with it is requested.

Files: `state.py` (chunked entry state, SHA-256
`25fbe24183a74412c2a7120e18d29b5287a375175737a908c13711363ff30768`),
`state-fast.py` (SHA-256
`aa2c3097160acdc151b45d42394e868d5869931bd24cf9ae06d008fee1df4124`),
`params.npz`, `instance.json`.
