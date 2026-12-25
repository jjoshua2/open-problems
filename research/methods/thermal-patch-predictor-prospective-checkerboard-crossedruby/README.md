# Prospective no-refit transfer: exact graph-only entropy patch selection

Two unseen actual QMBL spin-half families, checkerboard and crossed-ruby. This is an independent prospective **method test** of the frozen predecessor [thermal-patch-predictor](../thermal-patch-predictor), not a new ground-energy record or phase identification. Source metadata, predictions and local pre-benchmark freeze hashes, 26 exact spectral/entropy verification rows, 3 explicit rejects, nonwins and audit are archived. Chronological local freeze is not an externally timestamped preregistration.

| Family | Frozen P0 and P4 winner | Connected distinct graphs | Strict T/J | Worst interval regret |
|---|---|---:|---:|---:|
| Checkerboard S=1/2 | angle10, 10 sites | 9 | 0.013103740 | ≤0.011048% |
| Crossed-ruby S=1/2 | triangle_centers9, 9 sites | 10 | 0.005014290 | ≤0.013376% |

Both frozen P0 and P4 chose exactly the same optimal isomorphism class. P4 improved descriptive rank and midpoint MAE, not top-pick accuracy in this transfer. Measured graph-only pass .684473s and two selected proofs 5.1694s vs distinct connected exhaustive sweep 108.6338s (~18.6× observed selection-plus-proof reduction, not a universal or controlled repeated timing claim). Two disconnected RU controls kept and excluded from connected ranking; no coefficient refit. Larger patches sometimes lose due unbalanced edge incidence.

Independent audit reconstructed all 26 weighted covers on M=14 tori (original M=12), exact quantum spin moments by sparse integer Hamiltonian trace powers, all spectral eigenvalue bounds with independent proposals, alternate directed exp/log and every strict thermal endpoint. All independent entropy intervals are nested inside original frozen intervals. Source pin/current and prior class floors independently verified.

Actual physical consequences are deliberately narrow: checkerboard fixed **nonnegative summed interplaquette exchange** class excluded (not all arbitrary plaquette-separable states); crossed-ruby arbitrary **original six-site physical-ring separable mixtures** excluded below stated temperature; same selected beta gives stronger prior-class floor transfer T/J≤0.005596636. See [registered constraints](../../../CERTIFIED_PHYSICAL_STATE_RESULTS.md). No phase/critical-temperature, arbitrary entanglement-partition or transport claim.

## Immutable evidence and replay
- Original proof archive [base64](proof.tar.gz.b64), SHA256 `c16c1a911b27cbbf1e5e3fc220b661ddfb9bd34522c425aedd176d18f1b47905`; full [author proof](AUTHOR_PROOF.md).
- Independent audit archive [base64](independent-audit.tar.gz.b64), SHA256 `d62d6673dd4aa1e1f6229b67d6b82aab358f00a660be76d5b93d32cc24559086`; full [audit](INDEPENDENT_AUDIT.md).
Decode each archive separately, verify SHA256, extract in same workspace. Original directory `qmbl_entropy_patch_transfer`; independent audit folder `qmbl_entropy_transfer_audit_frozen`. From workspace parent check original `sha256sum -c qmbl_entropy_patch_transfer/PREDICTION_FREEZE.sha256`; from original folder check SHA256SUMS, run `python -B transfer_predict.py`, `OPENBLAS_NUM_THREADS=1 python -B benchmark.py --selected`, and full optional benchmark + analyze. For independent audit, copy independent scripts into workspace parent (or invoke by path with cwd parent so they locate original folder); run independent_geometry.py, independent_isomorphism.py, independent_spectral.py (one-thread NumPy/SciPy), independent_summary.py, independent_rank_cost.py. Audit folder SHA256SUMS verifies originals; replays output their own files and measured timings may vary.
