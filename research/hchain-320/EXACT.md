# Real H102 amplitudes across multiplet budgets

The [packer](pack_exact.py) exports the full spin-projected coefficients of a saved H102 singlet at one bohr. “Exact” here refers to preserving the stored state, including zeros, within floating-point accuracy. It says nothing about its ground-state error. No auxiliary component, smoothing or sector truncation is applied. Unsupported balanced inputs return log magnitude −∞. The [sampler caveats](../hchain-p200-support/SCORER.md) still matter.

The [JAX state](state_exact.py) derives the charge and twice-spin-projection ranges from the two corresponding lookup dimensions. A single integer array of column indices determines the contraction width at tracing time. Rows, columns and offsets describe each block in a flat float64 vector. The width is the largest individual matrix dimension, distinct from the multiplet count. On P200 the coefficient and lookup arrays match the [earlier export](../hchain-p200-support/EXPORT.md) element for element. Use the new packer for the added column indices.

| Audit | Charge radius | Twice-spin radius | Width | Blocks | Coefficients | Balanced strings with a structural path | Largest relative error on nonzeros |
|---|---:|---:|---:|---:|---:|---:|---:|
| [P200](audit200.json) | 4 | 4 | 62 | 9,244 | 5,208,100 | 1.31434% | 9.95 × 10⁻¹⁴ |
| [P256](audit256.json) | 4 | 5 | 78 | 10,160 | 8,324,179 | 2.15664% | 9.38 × 10⁻¹³ |
| [P320](audit320.json) | 4 | 5 | 99 | 11,080 | 13,117,154 | 3.11801% | 3.41 × 10⁻¹³ |
| [G320](auditG.json) | 4 | 5 | 111 | 10,868 | 12,921,979 | 3.01505% | 4.69 × 10⁻¹³ |
| [HG320](../hchain-profile-transfer/one/audit-HG320.json) | 4 | 5 | 111 | 10,868 | 12,921,979 | 3.01505% | 3.82 × 10⁻¹² |
| [HS320](../hchain-profile-transfer/one/audit-HS320.json) | 4 | 5 | 116 | 10,856 | 12,920,839 | 2.99368% | 2.37 × 10⁻¹² |

The [audit](audit_exact.py) exercises the verifier's in-process JAX loader, Flax wrapper and serialized symbolic-batch export. Each test uses 512 direct Born draws (seed 734), one same-spin hop from each, 2,048 balanced uniform rows (seed 735, generated before hops) and five deterministic rows. The hop indices are selected before updating occupations, with exactly two changed bits per row. The extra rows exercise the maximum and minimum charge and spin offsets and a widest block. Dynamic programming selects complete paths minimizing total squared prefix imbalances subject to each extreme.

All 3,077 tested rows per checkpoint agreed on signs and zero masks with right-to-left NumPy contractions using explicit occupied-mode inversions. Both implementations share the spin projection. The structural count is exact for the packed lookup and bounds nonzero support from above because of possible cancellations. It is independent of the empirical uniform sample. This check evaluates fixed configurations only and supplies no energy, scorer run or mixing evidence.

## Replay

Use the [P200 export environment](../hchain-p200-support/EXPORT.md), including block2 for packing, and extract each trusted checkpoint into its own folder. Start in this directory. The example uses the [unpacked P256 archive](../hchain-256/README.md). For P320 set `B=320` and use the corresponding `run/restore320` directory. For a P200 regression use `B=200` with its own restore directory.

```sh
H=$(realpath ../hchain-102-multiplets)
S=$(realpath ../hchain-p200-support)
export PYTHONPATH="$H:$S:$(realpath ../../verifier)${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
B=256
python pack_exact.py "$H/run/restore$B" "P$B" "out$B"
python audit_exact.py "out$B" "$H/instance.json" > "audit$B.json"
```

For the transferred G320 state, substitute `python pack_exact.py "$H/run/restoreG" G320 outG` and `python audit_exact.py outG "$H/instance.json" > auditG.json`. For the [polished checkpoints](../hchain-profile-transfer/REPLAY.md), use the same commands with the corresponding archive, tag and output directory. The exporter requires 375 multiplets for G320 and HG320, and 379 for HS320.

The matching inputs are `--state jax:state_exact.py:build --params "out$B/amplitudes.npz"`. The finite-only configurations for a log-amplitude comparison are in `finite_check.npz`. The full audit uses `support_check.npz` and compares masks separately to avoid subtracting infinities. No generated NPZ is needed in the repository.
