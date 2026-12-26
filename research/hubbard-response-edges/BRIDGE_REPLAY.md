# Replaying the matched Hubbard comparisons

[Findings](BRIDGE.md) · [Protocol](BRIDGE_DESIGN.md) · [Repeat decision](BRIDGE_REPEAT.md) · [Earlier conventions](DIRECT_REPLAY.md)

## Sampling and measurement

For a configuration x let ψᵢ be its eight translated component amplitudes including the fermion permutation signs. Let V = Σ ψᵢ², A = Σ ψᵢ and R = 1 + A²/(3V). The bridge draws from VR, retaining both coherent and incoherent support. Cauchy gives 1 ≤ R ≤ 11/3 on V > 0.

Choose i with probability ψᵢ²/V, rotate into that component, perform two sweeps of the reversible component kernel, then rotate back. The proposal is reversible for V by summing the component probability fluxes. Accept with min(1, R(new)/R(old)). Rejected rows stay in the data. [Sampling code](bridge_draw.py) uses the same [component implementation](orbit.cpp) as in the earlier direct study.

| Cell | Seed | Initial component sweeps | Discarded two-sweep updates | Retained | Acceptance on retained rows |
|---|---:|---:|---:|---:|---:|
| 6×16 | 68261 | 256 | 96 | 40 × 80 | 89.53% |
| 6×16 repeat | 68777 | 256 | 192 | 40 × 80 | 90.16% |
| 6×32 | 68267 | 256 | 96 | 40 × 80 | 94.66% |

Use all eight cyclic origins for each fixed window. With window amplitude a in units of √V, its raw importance weight is a²/R. Both the numerator and denominator of the ratio, including any edge contribution, carry 1/R. For a multiplier f, [joint.py](joint.py) computes the diagonal term from the original local energy weighted by f². It accounts for the change on bonds using the signed squared difference of f at both ends. The individual estimator balances the two orientations by the squared window amplitudes. The mixture variant uses V at the two endpoints. Each estimated bond term uses one uniform legal directed hop from a uniform row of each four-row block, multiplied by the degree and stride. There are 800 selected neighbors per run, 2,400 total. All parent and neighbor components were evaluated. These ratio estimates can have finite-sample bias.

Every uncertainty for a comparison comes from deleting a whole chain, keeping across-state covariance. In the diagnostic pool the two groups contribute 40 chains each. Importance-weight concentration is separate from Markov autocorrelation. For example the weight-only effective fractions on raw eight are .960 and .977 for the first 6×16 and 6×32 runs. These checks cannot prove equilibration. The largest discrepancy between retained and recomputed component log magnitudes was below 2.5 × 10⁻⁹. Signs agreed.

The reference multiplier is 1 − .06 tanh((e−e₀)6Ly/1.5). For the frozen mixed step use [basis and knots](step_curve.py) with the increments of [step_coeff.csv](step_coeff.csv). For the ratio trial write B for the same window applied to the components before the response factor. Multiply the signed sum A by 1 + (βr + γr²)/(1+r²) with r = 2(1−B/A). The previous coefficients are in [pack_inverse.py](pack_inverse.py). The new choices are .035 and .010. The curve fit and the ratio choices were frozen before the designated bridge draws. Per-component application can behave badly near cancellation and changes nodes in general.

## Check the stored draws

From a complete checkout of the research directory with NumPy and SciPy, run the following in a scratch copy. The audit reads the committed comparisons before the replay overwrites them. [Hashes](bridge-archive.sha256) cover the twelve binary parts. Each has 20 × 40 parent configurations X, component arrays x and y containing log magnitude, sign, energy per site and bare/response-corrected amplitude ratio. The child is reconstructed from the parent using rows and the degree, sign, endpoints and spin bit in m. Part zero includes the sampling diagnostics.

```bash
export OPENBLAS_NUM_THREADS=1
sha256sum -c bridge-archive.sha256
python bridge_exact.py
python bridge_audit.py
python bridge_stats.py
python motif.py
python select_step.py
```

The [exact tests](bridge_exact.log) sum every oriented edge for 36 and 64 finite signed configurations with synthetic amplitudes. Both balancing rules, weighted windows and all three kinds of multipliers match dense matrix products to 1.34 × 10⁻¹⁵. Omitting 1/R causes errors up to .17 and .061 on the controls. [The audit](bridge_audit.py) checks every sampled hop and reproduces all 240 rows. The motif and selective-step scripts also read the earlier direct archives. The latter measures a **different trial** for each cutoff. It retains the complete parent action in the energy estimator even when it omits terms inside the multiplier.

## Regenerate from frozen states

Use the Linux, NumPy OpenBLAS and C++ setup in [the earlier replay](DIRECT_REPLAY.md). In a fresh copy, move the archived bridge16, rep16 and bridge32 part files to a separate location first. The measurement script can resume partial runs with matching inputs. Keep the earlier direct and fresh archives for controls. Run the ordinary draw and measurement with Ly equal to 16 and 32 in turn.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=6
python fetch.py
bash build.sh
bash build_bridge.sh
python check_bridge.py
for Ly in 16 32
do
  python bridge_draw.py "$Ly"
  python bridge_measure.py "$Ly"
done
python bridge_draw.py 16 --repeat
python bridge_measure.py 16 --repeat
python bridge_stats.py
python selected_candidate.py
```

[Fused control](check_bridge.log) compared archived energies, bare amplitudes and one-row calls on both cells. The [selective trial](selected_candidate.py) first evaluates all signed amplitudes, then calls the local energy routine only for components meeting the cutoff, including ties. It uses the full weighted signed denominator. The untruncated baseline does a single pass. It requires nonsingular configurations just as the original research implementation did. This is a prototype for timing. It has no general fallback for a singular component or an exact cancellation.

The [timing log](selected_timing.log) combines the one-pass baseline and selective calls on identical rows, 80 configurations per case. Six OpenMP workers, BLAS limited to one. The implementation agrees with the archive calculation to 1.1 × 10⁻¹² or better in complex log amplitude. The 6×32 eight-component case used 249 of 640 actions, 12.35 vs 17.06 wall seconds, 14.85 vs 31.94 process CPU seconds. Thread contention and small batches limit the use of those times for prediction.

## Verifier and host memory

Checked the [pinned index](https://github.com/jjoshua2/open-problems/tree/bacdba2ef01e8880ec6ff4d97a3801de9a39d1e7) with `verify.py --pins`. The research verifier was `93bfcc4760c29f6d48468a032815febfd22f6ccd`, upstream pin `83528b6fd8fe40032b6ff4d97a3801de9a39d1e7`. The checkpoint and source hashes in [fetch.py](fetch.py) match the open states for [#225](https://github.com/quantum-many-body-leaderboard/open-problems/pull/225) and [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287). The instance hashes below match the current QMBL JSON at the check. See [scope](../../audit/scope.csv) for the warm-up fix descriptions. No historical pass is newly certified.

| Ly | Instance SHA-256 |
|---:|---|
| 16 | `16cb7a47a5c5d0abac52ea062030c268368bff921fe457aeed76d4833fbdc87b` |
| 32 | `673849f45f1ae0468401cf99afb5808c2e46b4f1bb5d98568115482f53ce06d0` |

The [memory patch](pack_lean.py) assigns rebuild workspace to a worker instead of to each chain. It shrinks the transpose buffer, clears the scratch owner and retains 128 chain slots. Larger batches use the existing general path. Generate [these builds](lean.log) locally from the same source files and weights.

```bash
python pack_windows.py
python pack_inverse.py
python pack_lean.py
python direct_hosts.py
python lean_check.py 16 lean_16
python lean_check.py 32 lean_three32
python lean_check.py 16 lean_ratio16
python lean_check.py 32 lean_ratio32
OMP_NUM_THREADS=1 python lean_check.py 32 lean_three32 --full
```

[Singleton and batch checks](lean_check.log) include 129-row fallback. Eight explicit connected-list energies per raw host agreed within 3.34 × 10⁻¹⁴ per site. A first [128-slot attempt](lean_boundary.log) was killed while other jobs were live. The [isolated retry](lean_boundary_retry.log) passed the 128 → 129 → 128 sequence, with maximum log discrepancy 5.58 × 10⁻¹¹.

The bundled verifier's isolated logpsi-check passed on 256 rows per build with zero phase error. Use the separate [verifier environment](../../VERIFICATION.md) and the corresponding instance file. The ratio references use the older pooled coefficients. No verifier score or pair was obtained in this experiment.

| Directory | Reference file | Largest absolute log error |
|---|---|---:|
| lean_16 | refs16.npz | [2.28e−13 or less](bridge-checks/lean_16.log) |
| lean_three32 | refs32.npz | [1.01e−12 or less](bridge-checks/lean_three32.log) |
| lean_ratio16 | check_lean_ratio16.npz | [1.64e−13 or less](bridge-checks/lean_ratio16.log) |
| lean_ratio32 | check_lean_ratio32.npz | [5.59e−11 or less](bridge-checks/lean_ratio32.log) |

Example using absolute paths in INDEX and INSTANCE from a clean experiment directory with the three-position host and reference copied in.

```bash
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" logpsi-check --host-chunk 8 --instance-file "$INSTANCE" \
  --state python:lean_three32/host_state.py:build --params lean_three32/state.npz --configs refs32.npz
```

[Matched 16-chain workload](cost_compare.log) used the same starting configurations, 2,304 proposals and 3,702 connected rows. Warm peak RSS fell from 426.7 to 240.2 MiB. Acceptance matched, with no time advantage in that test. The first original 64-chain attempt was killed before a warm result. The reduced host warmed at [854 MiB for 64](cost64lean.log) and [1,638 MiB for 128](cost128lean.log). The [workload generator](host_cost.py) simulates proposal and connected batches only. Its timing estimates ranged from roughly 11 to 31 hours per 131,072-sample score at the larger batch sizes on this shared host. It gives no energies or rigorous time bound. The bundled pair default permits four hours per score. An [older, incomplete two-position score](pair-evidence/README.md) had reached 8,192 samples in 4,669 seconds. These constraints led us to keep full measurement pending. Run the standard pair from a new directory on a suitable machine after confirming the live checkpoint, instance and verifier pin. Keep submission branches fixed during measurement.
