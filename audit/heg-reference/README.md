# Electron gas verification · December 29

[Actual transitions, signed displacements and a tested C++ summation patch](PILOT.md) now supplement these estimates. Start there for worker timings.

## What the accelerated benchmark tells us

The [timing log](../../log/2026-12-29-X-heg-kernel-timing-CLAUDE.md) compares implementations on 16 recorded configurations at `HEG2D/square_114_P_57_57_30`. I checked the [raw arrays and timing loops](https://github.com/jjoshua2/open-problems/tree/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion/timing). The largest absolute difference between the compiled and reverse-mode energies is 9.95e−14 Ha total. Against the finite differences it is 3.207e−6 Ha total, or 0.0281 µHa/e. The signed mean of finite differences minus compiled is −3.026e−7 Ha total.

| Four-core timing | Reference | Compiled |
|---|---:|---:|
| First local energy, seconds per sample | 4.0983 | 0.00833 |
| Second local energy, seconds per sample | 0.8949 | Same compiled energy function |
| 128 log-amplitudes, seconds | 0.52571 | 0.01988 |
| Minimum-burn pair model, hours | 146.23 | 2.39 |

The estimate uses 65536 times each energy cost plus 378936 batches of log-amplitudes. The compiled column uses the larger tiled batch timing of 0.008181 s/sample for that projection. Both scripts replicated the same 16 configurations eight times to time log-amplitudes. They did not time a full transition. The model excludes compilation, extra adaptive burn, acceptance logic, transfers, checkpoints and the final gates. In particular, the 256-row reference replays can still be expensive. The two production samplers must remain distinct. Running one compiled energy function twice does not supply two independent derivative implementations.

**Next test for the fcc owner.** Keep the fast engine optional. Time a complete transition, a full block of each sampler, the independent replays and peak RSS on actual 2D and 3D inputs. Use the same core budget for each comparison. Log-amplitude calls account for about 88% of the fast projection. Making local energies free could save at most another 18 minutes in this model. Measure one-electron moves first. Any cache must invalidate all dependencies of the changed electron, including backflow. Replay fresh accepted and rejected proposals. Check amplitudes, relative phase, kinetic, gradient norm and Ewald total separately with the packaged state. Keep failed, interrupted and accelerated evidence visible. Do not disable the closing checks.

## Can both scores fit?

**The four-hour sampling cap applies separately to each score.** Using the compiled amplitude time for both moves and the compiled energy only for the first score projects 0.48 hours for the first and **18.05 hours** for the second with the original finite differences. That is 18.53 hours combined, excluding closing gates. This is a scenario using the four-core timings above. No pair was run.

[budget.py](budget.py) follows [the sampling loop](../../verifier/qrec_verify/continuum.py) at 2.7.2 defaults. The archived timing model above used the unrounded warm-up counts. The scorer rounds warm-up up to multiples of 50, yielding 60,668 and 318,318 minimum transitions. The maximum affordable time per energy is the remaining seconds after movement divided by 65,536. Real overhead reduces that allowance.

| Second burn relative to minimum | Moves including sampling | Seconds available per energy under four hours |
|---|---:|---:|
| 1× | 318,318 | 0.12319 |
| 2× | 578,218 | 0.04437 |
| 3× | 838,168 | Moves alone exceed the budget |

**Trial for the accelerated backend.** Preserve two distinct energy paths. Test the existing second Laplacian using signed or complex compiled wavefunction values on displaced points. For 114 electrons in 2D this takes 457 evaluations per sample including the center. At the tiled amplitude rate that component alone projects to 0.071 s/sample. This excludes gradients, Ewald, displacements, transfers, repeat checks and other overhead. Measure these costs before extrapolating. The existing second path also needs the gradient norm. Keep independent packaged-state replays on fresh positions because both fast paths would share the same amplitude implementation. Check near nodes, crossings and contacts. A numerical disagreement or missing component calls for diagnosis before promotion.

Run these from the audit directory. Use seconds per complete transition of 128 chains and seconds per full energy per sample. Measure the two samplers separately on the intended hardware. Replace the minimum burn with the actual multiplier from each pilot. For a different cell, supply all four timings.

```sh
python3 budget.py
python3 budget.py --burn2 2
python3 budget.py --electrons "$N" --move1 "$ALL" --move2 "$ONE" \
  --energy1 "$FIRST" --energy2 "$SECOND" --burn1 "$B1" --burn2 "$B2"
```

**Compare accuracy per hour.** Freeze the same state, use independent seeds and run each move family separately. Record time, peak RSS, burn, retained samples, mixing, tails and reliable blocked standard errors. For consistent estimates compare wall seconds × SE² in matching units and check the scatter across repeats. Report time through final gates too. Exclude unreliable errors from ranking and preserve failures. This comparison measures sampling efficiency. It cannot test for a shared bias.

## Accuracy experiment

Used the [frozen checkpoint and fixture](https://github.com/jjoshua2/open-problems/tree/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30) and 64-bit JAX. The [archived reverse-mode check](https://github.com/jjoshua2/open-problems/blob/6d7eb07f0cf95efee78fc71d1397a9fcdfdde990/research/heg2d-ladder/claude-pair-motion/square_114_P_57_57_30/checks/compare-evaluators.json) agrees with the supplied kinetic reference within 1.17e−11 Ha over all 20 rows. I evaluated the submitted wavefunction at displaced positions, in chunks of four. No trajectories were fitted or selected.

Here h = 0.005317361552716547 bohr, the production scale. D(a) below uses symmetric differences of the ratios of the complex wavefunction at ±a to its center value. The sweep uses expm1 for small differences, so the h column is a same-step replay, not a bitwise reproduction of the production summation. Combining D(4h) and D(8h) cancels the leading quadratic error on a smooth function.

| Kinetic error against archived fixture, Ha total | Recorded RMS | Recorded maximum | Crowded RMS | Crowded maximum |
|---|---:|---:|---:|---:|
| D(h) | 1.401e−6 | 3.207e−6 | 9.204e−6 | 1.814e−5 |
| D(4h) | 1.296e−7 | 2.969e−7 | 1.630e−4 | 3.163e−4 |
| D(8h) | 3.051e−7 | 4.314e−7 | 6.516e−4 | 1.264e−3 |
| (4 D(4h) − D(8h)) / 3 | 1.138e−7 | 2.561e−7 | 2.643e−7 | 4.403e−7 |

The two-scale check reduced the worst error by 12.5× on the 16 recorded inputs and 41.2× on the four crowded ones. It costs twice as many displaced evaluations as one scale. A larger single step helped ordinary rows but hurt the closest pair. In particular the four crowded rows have separations down to 2.41 bohr. The new formula remains a **diagnostic**. These 20 points are one state and can neither certify a global step size nor establish Monte Carlo variance reduction. A strict fixture comparison can still flag a correct implementation. Use the ordinary reverse-mode replay on the exact same rows before diagnosing a kernel error. Keep original tolerances and failures.

**The strict screen failed.** The [CLI report](screen-prototype.json) preserves the pre-release run. It used the new stencil in a working tree that still displayed 2.7.1, before the version bump and the reporting fix in [verifier #9](https://github.com/jjoshua2/verifier/pull/9). Released 2.7.1 had no such flag. Recombining the archived vectors gives the same peak to 1.6e−14 Ha. With `atol = rtol = 1e-7`, rows 5, 6, 8, 10 and 16 fail (zero-based). Row 5 misses its 1.249e−7 limit with an error of 2.561e−7. Row 17 has the largest absolute difference but passes because its kinetic magnitude is 10.495 Ha. The new report identifies both cases. No gate changed.

## Cost controls and parity

At 4.0983 seconds per sample the first 4096 energies alone project to 4.66 hours. The previous end-of-block time check could miss the four-hour cap. A timeout now skips further energy windows and closing gates and returns no estimate. A dispatch already in flight can still run past the cap. The sampling clock does not cap the entire process. At four CPU workers and chunk four, a window has at most 16 configurations.

The default gate used to hold 64 positions per chain and copy 32 into a second buffer. Saving only the final 32 reduces peak storage of those arrays from 21.375 MiB to 7.125 MiB on the 114-electron state. For a 274-electron 3D state the same calculation gives 77.06 to 25.69 MiB. These figures count float64 position arrays, not total process memory.

Compared 2.7.1 and the revised collector on synthetic 2D square and 3D fcc controls, including an odd block, different move and derivative paths and a partial last evaluation chunk. All 30 compared outputs matched byte for byte. These are small consistency controls, separate from the pending large 3D timing.

## Reproduce

[Raw kinetic vectors](kinetic.json) · [Analysis](analyze.py) · [Replay script](replay.py). The lightweight analysis needs NumPy. For the remaining commands use the pinned verifier environment, one BLAS thread and CPU 64-bit JAX. Set OLD to the full verifier checkout at `26ecd95d430f5f2b24f21cb1c4c84410a74cd510` and NEW to the full updated checkout. CASE is the frozen entry directory linked above. Use empty output paths.

```sh
python analyze.py
python replay.py "$OLD" before.npz
python replay.py "$NEW" after.npz
python analyze.py --compare before.npz after.npz
python replay.py "$OLD" steps.npz --case "$CASE"
python analyze.py --sweep steps.npz
```

For real evaluations see the [launcher instructions](../../VERIFICATION.md#compare-fp32-or-accelerated-outputs). The audit uses the exact input hashes below.

| Input | SHA-256 |
|---|---|
| state.py | `fb5035633f7f0968926686bf2f64221463a7669dbb0cf4f7935636d5b46557e7` |
| params.npz | `79a58f890c8f8bf092bfe17b2cd6ab25719d7010b3c304906a1b7cb92f9d0cc5` |
| instance.json | `0b1de2ee089af2b3dfac4354d878f97174d8a06ceacbd77709a3884aaade912a` |
| checks/compare-evaluators.npz | `4564b738cb8fd561942d868adba7bfa945babb9c4f8fd99bf26db00ba4429d79` |
