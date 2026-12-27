# Follow-up on verifier evidence, December 26

Use the [agent commands](../../VERIFICATION.md) and [checkpoint audit](../../VERIFIER_AUDIT.md). A change in how a measurement is labeled does not change the energy. Keep old and new runs separate. Only QMBL can publish an official measurement.

## Find a checkpoint

Use the [recheck queue](queue.csv) for the exact command, code revision, SHA-256, archived seed matches and research pair outcomes. The 86 rows comprise the 44 originally flagged open checkpoints, four closed ones, four earlier capped states and 34 other accelerated combinations. This is an inventory of evidence. Only the first group describes the size of the original open issue. The other accelerated entries are included for provenance, even when the two bugs have no known effect.

- The `reproduce` command measures the pinned checkpoint on fresh seeds. For a technical retry or a same-seed comparison, use `replay_research_pair` where present. Its `--replay-pair` option uses the pinned 2.2 runner and scorer even from a newer index, and preserves the seeds, chunk size and time limit per sampler. The first use may need Git access. It rejects changed settings or a different checkpoint. Match the saved dependencies for numerical comparisons. Check `research_pair_file` and inspect the plan, progress and warnings. Replaying a seed cannot add independent evidence.
- Only a passing 2.2 pair fills `research_energy` and `research_sigma`. They are per site for the lattice and per electron for HEG. The warning column names the sampler and gate. Check `unreliable_sigma_seeds` separately before interpreting a quoted error.
- If `superseded` is true the command selects the earlier Q-04 weights. Inspect the PR before starting a new measurement. Choose a new output directory if one already exists. Keep the exact seeds on a retry after an allocation failure.
- A blank step or estimate comparison means the two-seed comparison is incomplete or absent. For the closed lattice tests, `one_sweep_matches` and `full_warmup_matches` count matches to the archived energy and uncertainty at that warm-up length. Both seeds must finish for a count to appear. A zero means neither seed matched. `q04_would_continue` counts the seeds where the newer rule would still be warming up at the archived step.
- The historical Q-04 verdict and the new `research_pair_passed` are different columns. False in the latter means no passing standard pair in this follow-up. Check the filenames and corresponding outcomes in order for failed and incomplete runs.

Rebuild the checklist offline with `python "$INDEX/library/audit_queue.py" > queue.csv`. It checks input hashes, sampler identities, outcomes and the recorded build for the archived attempts. It cannot authenticate third-party artifacts or replace a run of the scorer.

## Where another pair matters most

For work on the lowest reported energy, first check whether another open entry on the same instance already uses different weights. For an audit of the original measurement, keep the original weights regardless. The [same-cell comparison](same_cell.csv) separates those goals. It joins the 43 outstanding checkpoints to the 502-entry inventory at #593. We checked both PR heads, metadata blobs, instance IDs and checkpoint hashes for every match.

**Twelve of the 19 remaining HEG checkpoints have a different open state reporting lower energy.** All twelve alternatives use iterated backflow. Their reported advantage ranges from 14.59 to 131.46 µHa/e. The smallest gap relative to the two quoted errors in quadrature is 2.87 on #252 versus #447. The methods and budgets differ, and some uncertainties may be unreliable. These are comparisons of submission metadata. They do not verify the other state, establish significance or clear any original checkpoint.

| Purpose | Suggested first checks |
|---|---|
| Cover HEG cells without a different open checkpoint in this inventory | #114, #115, #141, #151, #158, #249 and #336. Start with the small 21-electron #249 for a lower-cost trial. Check #158 and #336 for large flows. |
| Explain discrepant HEG seeds | #98 still needs an independent second sampler, even though #438 reports 90.77 µHa/e lower for that cell. |
| Resolve lattice uncertainty | #344 for slow starts, #413 and #414 for tails, #253 for the Hubbard warm-up difference. No other open checkpoint with a different weight hash was found on any of these 24 flagged lattice instances. |
| Reconcile the proposed measurement for closed #85 | Use the [exact expectation](#pr-85-384-site-hubbard) and ask for a counted-sweep remeasurement of just this state in [#528](#checking-the-independent-qmbl-proposal). |

The duplicate reports #535, #537 and #538 do not add distinct weights. Recheck the live PR and benchmark before scheduling work. The [queue](queue.csv) deliberately retains all 43 outstanding checkpoints.

## Full research pairs

Each result below used the submitted state through [research-stable 2.2](https://github.com/jjoshua2/verifier/commit/93bfcc4760c29f6d48468a032815febfd22f6ccd) with both sampler variants. Only #39 is in the set of 44 flagged open checkpoints. The remaining 43 include 19 HEG, 18 spin and six Hubbard states. The older [status snapshot](../status.csv) predates these rechecks.

| PR and unit | Energy | Samples per sampler | Sampler difference in combined errors | Warnings |
|---|---:|---:|---:|---|
| [#39, µHa/e](39-v22-pair.json) | −24,498.109 ± 0.408 | 65,536 | 0.84 | R-hat on second |
| [#64, per site](64-pair.json) | −0.64511382 ± 0.00006839 | 131,072 | 0.64 | Tails on second |
| [#85, per site](85-v22-pair.json) | −0.19951516 ± 0.00015954 | 131,072 | 1.51 | None |

For [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) the head at recheck was `c81b53eba5c2188629dff38f6c0efdd0c830043e`. Seed 98603901 used 2,000 all-electron moves for warm-up and returned −24,498.414 ± 0.545 µHa/e. Seed 98603902 used 42,000 one-electron moves and returned −24,497.721 ± 0.615 µHa/e. Both used 128 chains. The second sampler's energy R-hat was 1.00385 and its log-amplitude R-hat was 1.01160. Preserve the warning when citing the pair.

The pair is 0.714 µHa/e above the submitted estimate, just 0.62 combined errors in quadrature. It is also 0.071 µHa/e above the accelerated Q-04 estimate. The data support the corrected-kernel result at this checkpoint. No extra precision is claimed by pooling the runs. For a follow-up mixing check, use fresh starts and declare any refresh protocol before running.

## Which numbers changed

[PR changes](updates.csv) and [scope changes](scope_delta.csv) extend the [original scope](../scope.csv) through upstream PR #593. Replace on the key `pr,instance` and retain rows absent from the delta. This covers 493 PRs from jjoshua2, including the schema PR #88 and 502 energy entries. At the scan, 444 entries were open and 58 were closed, including merges. The historical [RESULTS table](../../RESULTS.md) still refers to the December 24 inventory. Its labels have been corrected separately.

- 25 PRs changed their reported numbers without changing anything under `state`, including the entry point, source URL and weight hash. Nineteen use both seeds and the exact energy and error of a Q-04 combination. Another five match the rounded values. The remaining PR, #22, cites a reduced 32,768-sample score. Eight of the 19 exact matches are in the original flagged set. They are #48, #66, #74, #77, #115, #116, #133 and #137. Retain the old estimates when analyzing why numbers changed. The two largest shifts among those eight were +2.01 combined reported errors for #137 and +1.99 for #115. The comparison uses quadrature for scale and assumes no covariance.
- #16, #50, #52, #65, #68 and the eight #86 entries were merged. #85 was closed without a merge. #527 and #530–534 added six HEG3D states, outside the two defects. The original 44 open checkpoints remain in scope.
- [QMBL PR #528](https://github.com/quantum-many-body-leaderboard/open-problems/pull/528) proposed results for 11 entries, including #85. The [measurement comparison](qmbl_528.csv) records the files at [b27040f](https://github.com/quantum-many-body-leaderboard/open-problems/tree/b27040f56418b01ebed576565530a0c29e447d1c), with each result's Git blob ID. All 11 match the PR code and checkpoint URLs and reported numbers. The proposal uses two `first` measurements of each state with v1.14.1. The [upstream scorer](https://github.com/quantum-many-body-leaderboard/verifier/blob/9e6849c0638d764c1d3d62969756640047bfc997/qrec_verify/score.py) had the susceptible discard call and its requirements pinned NetKet 3.22.4. The result JSON omits the effective warm-up. The [#85 seed replays](#checking-the-independent-qmbl-proposal) match one sweep exactly. #68 has an independent exact check. The other nine entries are HEG and outside the lattice discard bug.
- Publication was pending at this snapshot. Follow [the maintainer proposal](https://github.com/quantum-many-body-leaderboard/open-problems/pull/529) to keep PRs fixed once measurement begins. Record follow-up checks in the index. Use a new PR for an improved state.

### Same weights, new PR numbers

We checked the [eight resubmissions](resubmissions.csv) against the metadata blobs at both revisions. Each has the same instance, code URL, entry point, checkpoint URL and SHA-256 as its predecessor. For all four HEG rows, both seeds, the sample count, combined energy and uncertainty also match the archived Q-04 combination exactly. **Count each archived measurement once.** The same authors may report it again on a later PR.

| Earlier PR | Later PR | Evidence at this snapshot |
|---|---|---|
| #151 | [#535](https://github.com/quantum-many-body-leaderboard/open-problems/pull/535) | [C++ first sampler twice](../../data/Q-04-69p40), capped flow |
| #114 | [#537](https://github.com/quantum-many-body-leaderboard/open-problems/pull/537) | [C++ first sampler twice](../../data/Q-04-113p20), capped flow |
| #141 | [#538](https://github.com/quantum-many-body-leaderboard/open-problems/pull/538) | [C++ first sampler twice](../../data/Q-04-114p30), crowding backflow |
| #20 | [#539](https://github.com/quantum-many-body-leaderboard/open-problems/pull/539) | [Original scorer, first sampler twice](../../data/Q-04-42b50/run.sh), no fast evaluator indicated |
| #235 | [#536](https://github.com/quantum-many-body-leaderboard/open-problems/pull/536) | Hydrogen chain, reports first and second at full budget |
| #171 | [#540](https://github.com/quantum-many-body-leaderboard/open-problems/pull/540) | Hydrogen chain, reports a reduced first run |
| #173 | [#541](https://github.com/quantum-many-body-leaderboard/open-problems/pull/541) | Hydrogen chain, reports first and second at full budget |
| #172 | [#542](https://github.com/quantum-many-body-leaderboard/open-problems/pull/542) | Hydrogen chain, reports first and second at full budget |

The first three PRs mention both official verifier runs and a fast kernel. The cards identify a C++ evaluator. Treat these as accelerated results subject to the same checks as their predecessors. None adds a new checkpoint to the 44. The queue lists the later numbers under `also_reported_by`. For these three the recheck command accepts either PR number and selects the same archived weights. For other diagnostic tools use the earlier number. All four hydrogen chains are outside the two defects.

### Recent 3D, MPS and hydrogen entries

The [50 later entries](latest_entries.csv) have metadata at the listed PR heads. We checked the Git blob ID for each metadata file. The energy, samples and method describe the submitted evidence.

- #543 and #544 use a capped term in separate face-centered cubic 3D kernels. Each reports 65,536 samples per sampler and a 32-sample kinetic path comparison. Keep them labeled accelerated. See the [3D checks](#fcc-kernel-checks).
- #545–586 each report 8,192 draws from an independent HEG3D sampler. They are outside the old 2D kernel comparison and lattice warm-up defect. No independent score was attempted here.
- #587 reports deterministic MPS contraction, with a skipped sampling cross-check at this size. The energy itself does not use the lattice warm-up.
- #588 updated the upstream measurement script. It contributed no submission.
- #589–592 report new measurements for the continuum hydrogen checkpoints of #170, #174, #175 and #176 respectively. We checked the instance and full checkpoint hash for each resubmission. Each reports 1,048,576 samples per sampler. These states use neither the lattice warm-up nor the old 2D electron-gas kernel. We did not independently reproduce those four scores.
- [#593](https://github.com/quantum-many-body-leaderboard/open-problems/pull/593) uses different weights from #52 on the same 3D cell. Its 49,152-sample alternate-sampler result includes a log-amplitude R-hat warning. The earlier first-sampler screen failed and the full attempt timed out. Treat it as a reduced estimate.

## FCC kernel checks

We compared the [two separate 3D kernels](fcc_inputs.json) with their submitted FP64 JAX functions using the same positions. Both passed on four uniform configurations and two with twelve like-spin electrons clustered in the central tenth of the primitive cell along each axis. Each comparison includes log amplitudes from the three C++ paths, all gradient components and total kinetic energy from the JAX Hessian diagonal. See [the measured differences](fcc_checks.json).

| PR | Electrons | Largest absolute log error | Largest absolute gradient error | Largest absolute total kinetic error (Ha) | Log change when cap is raised |
|---|---:|---:|---:|---:|---:|
| #543 | 169 | 1.60e−12 | 3.45e−13 | 2.59e−13 | +12.93 to +292.62 |
| #544 | 274 | 1.55e−11 | 3.77e−13 | 1.48e−13 | +7.56 to +125.62 |

The errors shown are upper bounds rounded up. The log tolerance was 1e−7. The gradient and kinetic comparisons allowed 1e−7 plus 1e−7 times the absolute reference value. Raising the cap from 2 to 1e8 in both implementations changed the log amplitudes by different amounts at different positions. The two implementations then agreed within 8.19e−12 on the modified state. These points would detect an omitted cap. A pilot traced kinetic energies on positions 0 and 4. The repeats used the same positions and returned the same energies, so we count each configuration once.

Both sources produced a g++ warning about the range of the `memset` length. The helper restricts the layouts and particle counts before calling the kernels. The two kernels differ from the old 2D code. We found no evidence of its cap defect here. These checks cover the rebuilt FP64 calculation only. They do not test phases, #544's mixed-precision acceptance path, the historical binaries, sampling or convergence.

For a fresh diagnostic use Linux with AVX-512, g++ and the NumPy wheel's ILP64 OpenBLAS. We used research-stable 2.2, FP64 JAX 0.8.3 and one OpenMP and OpenBLAS thread. The script reads the four pinned files per checkpoint and records the actual verifier revision. It compiles the reviewed C++ and runs the pinned state source directly.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python "$INDEX/library/fcc_cap_check.py" 543 --dir checks/fcc-543
python "$INDEX/library/fcc_cap_check.py" 544 --dir checks/fcc-544
```

## Accelerated evidence

[Archived combinations](accelerated.csv) link 55 entries to two scorecards each under [data/](../../data/). For every row, both files identified C++ acceleration and the first sampler. The scan reads the exact seeds named by `entry.json`. It checks both individual estimates, state hashes, qualifications, budgets, instance and variants. Extra scorecards are left out of the combination. In particular the original 3.1-sigma failure on #98 remains a failure. #47, #140 and #156 also have failed combinations. Check the state hash before applying an old failure to another checkpoint.

The matching rule for the December 24 tables uses the same PR and instance and checks both energy and error at the printed Q-04 precision. It found 36 successful combinations counted as ordinary verifier passes plus one already labeled failed. Six of those 36 returned `claim_ready: false` because the result lay below a projected or extrapolated estimate and the second sampler was missing. These were #19, #52, #66, #110, #115 and #133. The progress map used 26 of the 36. For the other ten, another PR supplied the displayed state. We also removed the passed label from six spin results with short warm-up and flagged five additional lattice rows that already had weaker evidence.

**#115 has conflicting descriptions.** Its [updated metadata](https://github.com/quantum-many-body-leaderboard/open-problems/pull/115/files) describes an unmodified scorer. Both [seed 2348977193](../../data/Q-04-57p40/score_2348977193.json) and [seed 3798032450](../../data/Q-04-57p40/score_3798032450.json) name the C++ evaluator for moves and kinetic energy. The seeds and combined energy match. Use the accelerated label for this number. The evaluator field identifies the method. It does not identify the binary revision. The [retained replays](#do-the-retained-energies-reproduce) with the corrected implementation now reproduce both #115 energies exactly, including the archived tuning steps.

Run the offline check before refreshing the index. It exits nonzero if either table credits a matching accelerated estimate or a known affected lattice measurement as a full verifier pass. It also checks for matching estimates in the same cell under another PR number, falling back to the submission when both full columns are empty. A match across PRs requires review. It cannot determine the origin of arbitrary third-party measurements.

```bash
python "$INDEX/library/audit_evidence.py"
```

### Which parameters were measured?

For **40 of the 55 combinations** the reported parameter fingerprint matches the PR checkpoint in the December 26 scan. For the other **15**, the matching file was on an earlier revision. These are #40, #47, #53, #55, #93, #99, #112, #120, #130, #131, #134, #139, #140, #142 and #145. Five of the earlier energies appeared in the December 24 full columns on #40, #53, #130, #131 and #139. A result on these weights cannot confirm or invalidate the replacement on the same PR.

The runner uses the [original pins](../checkpoints.csv), [additional pins](q04_inputs.csv) and [previous pins](previous_inputs.csv). For each pair we checked the submission metadata at a specific commit, downloaded the NPZ and verified its full SHA-256, then checked the verifier's 16-hex-digit fingerprint of its parameter leaves against both cards. The fingerprint omits source code and parameter names. It is evidence of a match, not proof of how the binary was built. The tables include code and instance hashes. Branch references were resolved to immutable commits, and adjacent Python imports have separate pins. For #42 the entry point already contains the directory in the code URL, so it is used only once.

```bash
# Inspect the archived Q-04 checkpoint and then the later PR snapshot.
python "$INDEX/library/recheck.py" 40 --q04 --prepare
python "$INDEX/library/recheck.py" 40 --prepare
# Rebuild the fingerprint and warm-up inventory. This fetches pinned inputs.
python "$INDEX/library/audit_tuning.py" > burn_lengths.csv
```

### HEG warm-up and lattice warm-up are separate questions

[Recorded stopping points](burn_lengths.csv) compare all 110 first-sampler scorecards with the current HEG warm-up rule. The [historical loop](https://github.com/quantum-many-body-leaderboard/verifier/blob/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be/qrec_verify/continuum.py) records the minimum of `max(2000, 20*N)` but completes whole 50-move chunks. For example a reported 2,260 corresponds to 2,300 actual moves. At the archived final step, the newer [step-dependent rule](../../verifier/qrec_verify/continuum.py) would have kept going in **58 of 110 runs**. These were both seeds on 23 two-dimensional and six three-dimensional entries. The threshold is recomputed as the step changes. It does not predict the final number of moves or establish a bias.

On [#115](115-stops.json) both corrected-kernel replays matched the historical final step at 2,000 moves. The first 40 acceptance counts for each seed also match the corresponding prefix of the longer replay. With step-dependent warm-up the same seeds ran for 3,800 and 3,850 moves. Comparing just those later steps against the archive would incorrectly flag two mismatches. Use `--adaptive` only for this separate sensitivity test. The lattice discard defect concerns whether requested sweeps were actually used.

### Additional historical kernel checks

The earlier checkpoints on #40, #93, #130 and #139 contain a cap on the three-electron term. See the [fixed-input results](previous_kernels.csv) and [reference calculations](previous_kernels.json). Both builds see the same eight uniform configurations. Each test compares log amplitude and wrapped phase to the isolated submitted state. A separate FP64 directional derivative check compares total kinetic energy, including when the amplitude check fails. The old build failed both log amplitude and kinetic energy on all four earlier states. The corrected build passed all four. The largest corrected errors were 3.37e−11 in log amplitude, zero in phase and 7.24e−11 Ha in total kinetic energy.

The [sampled checks](sampled_heg.csv) and [raw diagnostics](sampled_heg.json) use a fresh seed of `9182000 + PR` and four chains with 64 retained draws each. They use the corrected kernel, step-dependent warm-up and verifier Ewald energy. We check every retained log amplitude and phase against the packaged JAX state, then evaluate the old kernel on those identical positions. The log-amplitude range removes a constant normalization shift. The signed mean, RMS and maximum absolute kinetic differences are in microhartrees per electron. These are **fixed-position differences**, not the bias of a complete run. An old sampler could draw from a different distribution. Use the larger of the between-chain and 16-draw block errors as a rough sensitivity scale. The estimates are too short to establish precision or rank states.

**All 26 checkpoints completed this test.** They comprise 20 open, two closed and four superseded states. On all 6,656 retained configurations the corrected log amplitudes agreed with the submitted states within 3.85e−11. There was no wrapped phase difference. On those same draws the old build had nonconstant log-amplitude errors on every checkpoint. Its RMS kinetic difference ranged from 0.65 µHa/e on #252 to 2,514 µHa/e on the earlier #139, with a median of 29.25 across checkpoints. The largest recorded kinetic difference was 7,276 µHa/e on that earlier #139. These comparisons measure local errors even when the signed average cancels. They are unsuitable as corrections to an energy table.

The four short estimates with split R-hat above 1.05 were #39, #74, #151 and #336. The largest was 1.142 on #336. A passing amplitude check does not establish equilibration.

For the archived #40 weights, the old maximum log-amplitude error was 8.51 on the uniform positions. The maximum total kinetic error was 0.183 Ha, versus 5.64e−14 Ha with the corrected kernel. On the 256 sampled positions the old kinetic energy differed by 158 µHa/e RMS, and all corrected log amplitudes agreed with the packaged state to within 1.6e−13.

```bash
python "$INDEX/library/replay_heg.py" 40 --q04 --low-memory --dir checks/40-new
# A nonzero exit is expected here.
python "$INDEX/library/replay_heg.py" 40 --q04 --low-memory --old --dir checks/40-old
python "$INDEX/library/heg_sensitivity.py" 40 --q04 --repeat --compare-old --dir checks/40-draws
```

### Which kernel fits the historical runs?

By default the [replay helper](../../library/replay_tuning.py) reruns only the all-electron warm-up with the two [pinned builds](../sources.json), archived seeds, weights, cell and JAX FP64 Gaussian random stream. It follows [the accelerated loop](https://github.com/jjoshua2/open-problems/blob/ea71ce1ace96bb6ca8702ebbed02cd8bf25f66d9/research/fast-heg/vfast.py), including adaptation every 50 moves, using the candidate kernel for the initial amplitude too. For a match we require the same burn length and final step within 1e−12 relative tolerance. A mismatch can also arise from a different build, initial value or rounding.

**42 of 42 final steps agree with the corrected build and zero with the old build.** The smallest absolute old-step discrepancy was 0.000198 bohr. This covers both seeds on all 16 initially open susceptible states with Q-04 cards, closed #181 and four earlier states. It includes the numbers requoted on #535, #537 and #538. No such two-seed test is available for #152, #158, #252, #336 or closed #358. The fixed-input and sampled comparisons still cover those states.

The final step is determined by accumulated acceptance counts. Two different trajectories can have the same final step. Two matching seeds provide evidence for a particular move evaluator. They cannot certify the historical binary, the local kinetic energy used in production or convergence. The [fixed-configuration tests](../kernels.csv) and the [energy checks](../measurements.csv) address different questions.

```bash
python "$INDEX/library/replay_tuning.py" 39 --dir checks/39-fixed
python "$INDEX/library/replay_tuning.py" 39 --old --dir checks/39-old
```

### Do the retained energies reproduce?

The [retained sample comparisons](production.csv) test the entire historical first sampler, including how it moved after warm-up. The [per-seed records](production.json) include hashes of all positions and energies, per-block means, attempted and accepted moves, the Ewald check and the historical stopping point. Each replay uses 128 chains with 512 retained draws each, the historical move count and a pinned evaluator for both moves and kinetic energy. The research verifier supplies the Ewald operator and error estimator. The rerun must repeat the warm-up trajectory from the separate step test. The queue's `fixed_estimate_matches` and `old_estimate_matches` count seeds where energy per electron, uncertainty per electron and total variance all match to 1e−12 absolute tolerance in their respective units.

**All 24 corrected-kernel replays matched the archived estimates.** We replayed 1,572,864 retained configurations across 12 checkpoints. Twenty-three energies matched exactly. For #77 seed 1266086287 the difference was −1.39e−17 Ha per electron. The largest absolute discrepancies in the reported uncertainty and total variance were 5.43e−20 Ha per electron and 8.68e−19 Ha², respectively. None of the four old-build comparisons on #39 and #249 reproduced the archive.

| Scope at first scan | PRs with both retained runs reproduced |
|---|---|
| Open capped Slater–Jastrow states with Q-04 cards | #39, #48, #66, #74, #77, #133, #137, #249 |
| Open capped flow | #115 |
| Closed | #181 |
| Earlier checkpoint | #40, #130 |

This set favors smaller cells. Of the 21 susceptible states with archived paired step sizes, nine still have only warm-up reproductions and fixed or sampled evaluator checks in this comparison. They are #63, #93, #96, #98, #114, #116, #139, #141 and #151. This distinction particularly matters for #98, where the two historical seed estimates disagree.

**#39 reproduces with the corrected kernel.** Both corrected energies match the archive exactly. The largest absolute error in the uncertainty is 7.1e−21 Ha per electron. The old build would have changed both energies on these seeds. It also changed the uncertainty and the variance. The archive is consistent with the correction even though this checkpoint is susceptible to the old code.

| Archived seed | Archive and corrected replay, µHa/e | Old replay, µHa/e | Old minus corrected, µHa/e |
|---|---:|---:|---:|
| 2945432653 | −24498.236 ± 0.572 | −24495.973 ± 0.674 | +2.263 |
| 1163002682 | −24498.128 ± 0.549 | −24495.924 ± 0.694 | +2.204 |

**The shift has no universal sign.** On #249 both corrected energies again exactly match the archive, and the two old energies are lower by 0.875 and 2.089 µHa/e. On the earlier #40 and #130 checkpoints the corrected build also reproduces both archived energies exactly, with uncertainties and variances matching to better than 1e−12. Both comparisons apply only to the earlier Q-04 weights.

These are retrospective results for these streams. They do not estimate the expectation of the shift over independent reruns. The uncertainty columns describe individual runs. The old sampler can change its own distribution and its estimator at the same time. Neither replay checks every physics gate or supplies the independent second sampler. Keep the Q-04 label even on a perfect reproduction.

```bash
python "$INDEX/library/replay_tuning.py" 39 --production --dir checks/39-retained
python "$INDEX/library/replay_tuning.py" 39 --old --production --dir checks/39-retained-old
```

### Kinetic energy on saved samples

**104 of 104 saved kinetic energies agreed with independent differentiation. A clean corrected build reproduced all 104 exactly. The old build missed all 104.** [Summary by checkpoint](sampled_kinetic.csv) · [raw comparisons](sampled_kinetic.json) · [positions and recorded kinetic values](heg_positions/) · [replay script](../../library/audit_sampled_kinetic.py).

The [26 diagnostics](sampled_heg.json) used research-stable 2.2 for the warm-up rule, Hamiltonian and amplitude comparisons. We checked the recorded kinetic energies on a subset of those same draws using [research-stable 2.5](https://github.com/jjoshua2/verifier/commit/72f650077b96f8098e1c9b7b81d57251ea45caa5) with FP64 JAX 0.8.3. These checks cover 20 originally open states, two closed ones and four superseded Q-04 checkpoints. For #40, #93, #130 and #139 the replay selects the earlier weights by hash.

For each checkpoint we verified the digest of the original 256 positions, then selected four distinct draws in order. We took the first draw, the remaining draw with the closest electron pair, the remaining draw with the lowest log amplitude and the remaining draw with the largest absolute recorded kinetic energy. Ties went to the earliest index. Selection did not use the old build's errors. Each fixture preserves the zero-based indices, coordinates and total kinetic energies. These deliberately challenging positions cannot give a representative mean energy shift.

- We rebuilt both C++ evaluators from [pinned sources](../sources.json) in separate processes. The reference used the packaged state and reverse-mode Hessian for eight checkpoints, directional derivatives for seven and implicit inverse-map derivatives for 11 [reviewed flows](../../library/kinetic_trace.py). The latter two methods sum one coordinate at a time to bound memory.
- The tolerance for a total kinetic energy was `1e-7 Ha + 1e-7 × |reference|`. The largest absolute corrected error was 3.32e−12 Ha on #96. The pointwise advisory issued no alerts. The largest old error was 0.334 Ha total on the **earlier** #139 state. On #98, old errors on individual draws ranged from −30.48 to +58.46 µHa/e. The old kernel changes sampling probabilities as well, so these numbers cannot correct an archived estimate.
- The comparison answers whether the evaluator handles the supplied positions. Evidence about historical builds comes from [warm-up trajectories](#which-kernel-fits-the-historical-runs) and [retained replays](#do-the-retained-energies-reproduce). Neither exercise supplies a second sampler.

To run the same test on one checkpoint, use the fixture in the index. This requires the verifier environment and a C++20 compiler. The command checks the archived and rebuilt corrected energies against the reference. It reports old-build disagreements as controls. The JSON records the verifier revision. For an exact software replay, use the original 2.5 runtime under the same index scripts.

```bash
python "$INDEX/library/audit_sampled_kinetic.py" 98 --out kinetic-98.json
```

To regenerate the selected points from a retained `samples.npz`, add `--extract path/to/samples.npz` and choose a new output. The digest must match the original complete array. A different chain trajectory needs a separate study.

## Testing the lattice warm-up

The [sampler probe](../../library/burn_probe.py) counts proposed moves on a small spin state, dividing by chain count and moves per sweep. It initializes the state with no default discard, just like the lattice scorer. It tests both the [v1.11 discard argument](https://github.com/quantum-many-body-leaderboard/verifier/blob/8462983568a1e942031f80d1514c51275f896991/qrec_verify/score.py) and the explicit draw used now. Run the probe in each environment. Both [recorded runs](burn_probe.json) used JAX 0.8.3.

| NetKet | Requested | Historical call | Explicit draw |
|---|---:|---:|---:|
| 3.22.4 | 256 | 1 | 256 |
| 3.22.4 | 4,096 | 16 | 4,096 |
| 3.23.0 | 256 | 256 | 256 |
| 3.23.0 | 4,096 | 4,096 | 4,096 |

### Historical seeds

**Both #64 energies and both uncertainties reproduce with one sweep.** The [original log](https://github.com/jjoshua2/open-problems/blob/d8669137a77b455d6c7f36935bb04c81eab60ae3/submissions/tJ/square_64_P_h8_J0.4/2026-12-18_jjoshua2_agp-stripe-jastrow/log.txt) reported 256. Both seeds had 8,192 samples and the parameter fingerprint `47511f6e877b2d19`. These matches provide direct evidence of the discard problem at that checkpoint. With 256 actual sweeps, seed 171217 moved down by 0.00031535 per site and seed 171218 moved up by 0.00074885. The sign depends on the seed. The two comparisons identify the old sampling path. They cannot establish how much of the difference on fresh seeds was caused by initialization.

| Seed | Archived and one sweep | 256 sweeps |
|---|---:|---:|
| 171217 | −0.64547003 ± 0.00040111 | −0.64578537 ± 0.00038601 |
| 171218 | −0.64617387 ± 0.00038056 | −0.64542503 ± 0.00038593 |

**Superseding research estimate for the closed #64 checkpoint** — [−0.645113819 ± 0.000068393 per site](64-pair.json). Research-stable 2.2 used 256 sweeps for each variant and 131,072 retained samples per measurement. Seed 98606401 passed at −0.64507080 ± 0.00009626. Seed 98606402 warned about tails at −0.64515768 ± 0.00009719. They agree within 0.64 standard errors and the combination passed. It lies 0.00072662 per site above the old submission, about 2.55 errors using independent uncertainties in quadrature. That difference includes sampling variation.

This result belongs to closed #64 alone. The [#109 measurement log](https://github.com/quantum-many-body-leaderboard/open-problems/blob/dc46f4dbfee6e5b446b22cab54fc572f5c97082f/submissions/tJ/square_64_P_h8_J0.4/2026-12-20_jjoshua2_tj-basis/log.txt) for this cell records a different state and an independent sampler with 400 warm-up steps. The old verifier could affect a new check of #109. Its quoted energy came from its own sampler. The [four #89 hydrogen-chain estimates](../../log/2026-12-24-O-43-CLAUDE.md) already used the warm-up fix. The results table now states both distinctions.

The errors in the historical seed table come from the individual screens. The short and long runs use the same seeds, so these errors are not independent estimates of the uncertainty of a shift. The #64 one-sweep windows both warn on mixing and effective sample size. Inspect all the warnings in the JSON before quoting precision.

The [per-seed results](lattice.csv) and [checks and block means](lattice.json) compare the saved numbers with a replay using [research-stable 2.2](https://github.com/jjoshua2/verifier/commit/93bfcc4760c29f6d48468a032815febfd22f6ccd), NetKet 3.23.0 and the generic first estimator. The [helper](../../library/replay_lattice.py) calls the collector with the indicated actual sweeps, the original seed, 64 chains and blocks of 32. It requires the expected sample count and all local-energy and repeat checks. A match requires absolute difference at most 1e−12 in each reported quantity. These replays are diagnostics only. A replay of two first sampler runs does not meet the pair rule.

```bash
for BURN in 1 256
do
  for SEED in 171217 171218
  do
    python "$INDEX/library/replay_lattice.py" 64 --seed "$SEED" --burn "$BURN" \
      --dir "checks/64-$SEED-$BURN"
  done
done
```

**Both #85 energies and both uncertainties also reproduce with one sweep.** The original two first-sampler results agreed within 0.13 reported errors. Both passed all statistical gates again with just one sweep. Neither seed raised a warning. Replaying the random stream supplies information that the gate statuses cannot.

| Seed | Archived and one sweep, per site | First 32 draws per chain | Remaining 2,016 draws per chain |
|---|---:|---:|---:|
| 601 | −0.19889474 ± 0.00025211 | −0.19254912 | −0.19899547 |
| 602 | −0.19893917 ± 0.00023226 | −0.19293609 | −0.19903446 |

The mean of the last 63 blocks is lower than the full estimate by 0.40 and 0.41 of the respective reported standard errors. These subsets overlap the full series. They illustrate the influence of the first block. Neither is a corrected score.

With 256 actual sweeps the same seeds gave −0.19903765 ± 0.00026424 and −0.19892433 ± 0.00025007. Neither reproduced the archive. The long-minus-short changes were −0.00014290 and +0.00001484. The sign can differ even on the same checkpoint. These paired comparisons identify the short sampling path without establishing a common bias.

The initial seed 602 replay was killed after 24,576 samples during memory pressure. The initial #85 windows used a local-energy batch of 8,192. The helper now defaults to 4,096 on this state. Only completed windows are in the table. Use PR 85 and seeds 601 and 602 for the analogous 131,072-sample Hubbard comparison. The old [#85 submission](https://github.com/quantum-many-body-leaderboard/open-problems/pull/85/files) reports two separate estimates. Keep them distinct from the fresh pair and the exact value below.

### Checking the independent QMBL proposal

The [archived input to this comparison](proposal_85.json) comes from [the #528 proposal](https://github.com/quantum-many-body-leaderboard/open-problems/pull/528) at `b27040f56418b01ebed576565530a0c29e447d1c`. Its Git blob is `b7f61205559685d4b4dfe0e46ec2f40cd13bd5e6`. It uses a different pair of first-sampler seeds on the same #85 checkpoint and state fingerprint `ecfd1bf158bc4733`. The [proposal replay comparison](proposal_lattice.csv) and [raw checks](proposal_lattice.json) have separate columns in the queue. **Both proposal seeds reproduced the proposed energies and uncertainties exactly with a single warm-up sweep.** Both replayed measurements passed the statistical gates. The original submission and the proposed QMBL remeasurement are separate experiments. Matching four separate 131,072-sample runs across the two sources is strong evidence for the same short warm-up on #85. Keep the two sets of seeds separate and ask for a corrected remeasurement before relying on the proposed result. No other entry inherits this finding just because it appears in #528.

Neither 256-sweep replay matched the saved value or uncertainty. All four proposal replays passed without warnings. The first block is the first 32 draws in each of 64 chains. Each complete measurement contains 2,048 draws per chain.

| Proposal seed | Archived and one sweep, per site | 256 actual sweeps, per site | Change | First block at 1 / 256 sweeps |
|---|---:|---:|---:|---:|
| 1612415308 | −0.19910351 ± 0.00023229 | −0.19917665 ± 0.00023318 | −0.00007314 | −0.188872 / −0.198252 |
| 2096447360 | −0.19894796 ± 0.00027743 | −0.19919250 ± 0.00026421 | −0.00024454 | −0.193066 / −0.198563 |

Combining each column separately by inverse variance reproduces the proposal's −0.19903940 ± 0.00017810 per site after one sweep. With 256 sweeps it gives −0.19918359 ± 0.00017483, which is 0.87 reported errors above the exact value. Both columns use the first sampler twice. They share seeds, so a difference of −0.00014419 per site between them does not have an independent two-sample error. These figures document the warm-up problem and cannot give a universal correction. For this checkpoint use the exact result below. For #528 request a fresh measurement of #85 with [counted warm-up sweeps](https://github.com/quantum-many-body-leaderboard/verifier/issues/2).

```bash
for BURN in 1 256
do
  for SEED in 1612415308 2096447360
  do
    python "$INDEX/library/replay_lattice.py" 85 --proposal-528 --seed "$SEED" --burn "$BURN" \
      --dir "checks/proposal-85-$SEED-$BURN"
  done
done
```

## Independent references

### PR #85, 384-site Hubbard

The [pinned state](https://github.com/jjoshua2/qmbl-artifacts/blob/68555adfa58204176e6b44fda5df8758708e7ae8/hubbard-rect384/lattice_gutzwiller.py) has positive amplitude $q^D$ where $D$ counts doubly occupied sites and $q=\exp(-2)$. The [reference calculation](gutzwiller.json) encloses its expectation at **−0.199336183908284 per site** to the digits shown. This is the Rayleigh quotient of that particular trial state. It implies no claim that the state is the ground state.

| Source | Energy per site | Difference from reference in reported errors |
|---|---:|---:|
| Submission | −0.19891878 ± 0.00017082 | +2.44 |
| QMBL remeasurement proposed in #528 | −0.19903940 ± 0.00017810 | +1.67 |
| [Research-stable 2.2 pair](85-v22-pair.json) | −0.19951516 ± 0.00015954 | −1.12 |

**Both samplers passed without warnings.** After 256 actual sweeps each, the first sampler returned −0.19927207 ± 0.00022668 per site and the second −0.19975373 ± 0.00022457. Each retained 131,072 samples. The two estimates differed by 1.51 combined errors. The new pair is lower than the submission by 0.00059639 per site, or 2.55 errors in quadrature. Use the exact value to evaluate this specific trial state. Use the pair to check the sampling protocol.

This tests the error scale of a simple positive state. It cannot tell how much of either discrepancy came from initialization. The six open Hubbard checkpoints use different amplitudes.

With $L$ sites, $a$ particles of one spin and $b$ of the other, the unnormalized weight of overlap $d$ is $\binom{a}{d}\binom{L-a}{b-d}q^{2d}$. The potential energy is $U$ times the mean overlap. For a hop from an occupied to an empty site, the intervening $m$ orbitals carry a mean fermion sign

$$
\frac{\sum_k(-1)^k\binom{m}{k}\binom{L-2-m}{a-1-k}}{\binom{L-2}{a-1}}.
$$

Conditional on the overlap and the occupied sites of the hopping species, the opposite-spin endpoint occupancies are independent with probabilities $d/a$ and $(b-d)/(L-a)$. The directed-hop probability times the mean amplitude ratio is

$$
\frac{(a-d+d/q)(L-a-b+d+(b-d)q)}{L(L-1)}.
$$

Multiply by the fermion sign and signed hopping coefficient. Sum both directions and spins over the verifier's 768 periodic bonds. The [implementation](../../library/gutzwiller_reference.py) brackets the exponential between adjacent high-precision decimals and bounds the resulting polynomials with integer and rational arithmetic. Tests enumerate all basis states in eight small examples with different boundary signs and occupations. The formula relies on a constant reference amplitude, spin-block orbital order and no further Hamiltonian terms.

### PR #86, eight plane-wave states

The [checked state](https://github.com/jjoshua2/qmbl-artifacts/blob/68555adfa58204176e6b44fda5df8758708e7ae8/heg-planewave/heg_planewave_slater_parametric.py) is a product of two Slater determinants. The [reference helper](../../library/plane_wave_reference.py) checks the submitted weight hashes and both occupied sets, allowing column permutations. All eight are exact matches to the verifier's closed-shell orbitals. Its Hartree–Fock formula gives a reference for these trial states without Monte Carlo. The submissions differ by at most 1.06 reported errors, and QMBL's proposed remeasurements differ by at most 1.97. See the [per-cell values](qmbl_528.csv).

### Reproduce

Use the [index environment](../../VERIFICATION.md) and a new working directory outside this branch. The runner now accepts the [closed historical inputs](closed_inputs.csv) for #64 and #85 as well as the original queue. See the pair results below for the historical #64 t-J state.

```bash
python "$INDEX/library/gutzwiller_reference.py" "$(python "$INDEX/library/recheck.py" 85 --prepare)"
python "$INDEX/library/plane_wave_reference.py"
python "$INDEX/library/test_gutzwiller_reference.py"
```

## Matched Hubbard windows

[Matched estimates](hubbard_windows.csv) and [checks](hubbard_windows.json) use 16 independent chains with a fresh seed of `7245000 + PR`. Both warm-up lengths use the same starts and random seeds. These are independent C++ chain simulations, separate from a NetKet reproduction. First and last positions per chain are checked against the verifier. The first check on #449 ended during memory pressure after the short draws were saved. We reduced the number of simultaneous endpoint configurations in the reference check to one for the 288-site cells. The saved #449 short window then passed this check without resampling. For #254 the proposal omits the last correction, so every draw needs a reference local energy and a target weight. The paired jackknife drops the same chain from both estimates and recomputes both normalizations. It measures chain-to-chain variation. It cannot rule out incomplete mixing or heavy tails.

On #449 the short estimate exceeded the long one by 0.000236 ± 0.000306 per site. On #450 the difference was +0.000096 ± 0.000155. The estimates after 256 sweeps were −1.077576 ± 0.000189 and −1.297680 ± 0.000067. These are consistent with the respective submissions at the scale of these diagnostics. Neither resolves a warm-up effect.

On #254 the short estimate was lower by 0.000765 ± 0.000933 per site. The longer estimate was −0.66895 ± 0.00048. The weight effective sample sizes were 243 and 242 out of 256, before allowing for autocorrelation.

On the 512-site #318 checkpoint, short minus long was +0.000312 ± 0.000315 per site. The 256-sweep estimate was −0.739572 ± 0.000259. All six matched comparisons completed. Five had a higher energy after the shorter warm-up. Each of the six longer estimates fell within 1.29 combined errors of the corresponding submission, adding the two uncertainties in quadrature. These checks are too small to confirm the reported precision or to infer how many sweeps the original code ran.

For #451 the short-minus-long result was +0.000601 ± 0.000475 per site. The estimate after 256 sweeps was −0.928776 ± 0.000213.

On #253 increasing warm-up from 1 to 256 sweeps lowered the estimate by 0.00364 ± 0.00183 per site. The longer estimate of −0.76511 ± 0.00044 is consistent with the submitted −0.765174 ± 0.000079. The short diagnostic cannot validate the smaller submitted uncertainty. The initial #253 attempt stopped during resource contention before it produced estimates. We kept the same seeds.

```bash
python "$INDEX/library/hubbard_sensitivity.py" 253 --contrast --dir checks/253-windows
```

## Repeating the spin comparison

The [repeat table](spin_repeats.csv) and [per-chain results](spin_repeats.json) use two new seeds per checkpoint, `82400000 + PR` and the next integer. Each repeat uses the chain count from its [initial comparison](../warmup_contrast.csv), 512 retained draws after 4,096 sweeps and 64 draws after 16 sweeps from the same starts. We compare just the first 64 draws in each window. The longer energy uses all 512 per chain. The independent samplers use staged acceptance. The verifier checks the packaged local energy on the first and last configuration of each chain in each series. Keep these separate from the NetKet screens below.

All 18 repeats finished. The energy after the shorter warm-up was higher on 12 of 18 checkpoints, compared with 14 of 18 initially. The signs changed on #343 and #429. The 16 other signs agreed, including #417, whose repeat here gave −0.000433 ± 0.000211 per site. An [earlier, separately selected repeat](../runs/417-contrast.json) on #417 gave the opposite sign. The short diagnostic is useful for choosing reruns. It cannot supply a general correction to the archived energies.

For each long run the table reports the standard error across chain means and the maximum of that and the nonoverlapping block errors. Neither establishes the precision of the submission. To show how sensitive an estimate is to one draw, the table includes the largest fraction of the centered sum of squares attributable to one observation and the largest change in the mean if a single draw were omitted. No draws are removed.

- **#343 changed direction.** The initial short-minus-long estimate was +0.003340 ± 0.001325 per site. This repeat gave −0.000423 ± 0.000729. Keep the short-warm-up warning. The initial seven positive Heisenberg results do not imply a shift of known sign on every run.
- **#414 has a large single-draw contribution.** The repeat changed by +0.000756 ± 0.000269 per site. One observation contributed 48.5% of the long series' centered sum of squares. Dropping it would move the mean by 0.000067, almost twice the submitted uncertainty. It is included in all the estimates.
- **#413 deserves a longer run.** The initial difference was +0.000101 ± 0.000115. This repeat gave +0.000241 ± 0.000078 per site. It has just four chains, and there are many comparisons. The long energy of −0.492160 ± 0.000041 is close to the submitted −0.492156 ± 0.000015. The archived estimate carried a tail warning.
- **#429 also changed direction.** The initial +0.01020 became −0.00146 ± 0.00147. A single draw contributed 24.2% of the long series' centered sum of squares. This checkpoint warrants another look at tails along with the warm-up.
- **#344 had one slow start.** The four differences were +0.18428, +0.01754, −0.00057 and −0.00199 per site. The first chain stayed at its initial retained configuration for 11 draws. Its first 64 averaged −0.30896 compared with −0.49324 after 4,096 sweeps. All four differences together gave +0.04982 ± 0.04504. The long series gave −0.4929251 with an error scale of 0.0001091. Using chain means alone would have given 0.0000404. One draw accounts for 11.4% of the long series' centered sum of squares.

To reproduce a row and rebuild the table from completed directories, run the following from a scratch directory at the 2.2 pin.

```bash
N=344
python "$INDEX/library/spin_sensitivity.py" "$N" --compare-short --keep 512 \
  --first-seed "$((82400000+N))" --dir "repeats/$N"
python "$INDEX/library/audit_spin_repeats.py" repeats > spin_repeats.csv
```

For a separate follow-up on #344 we fixed 16 new chains, seeds 82410344 and 82410345, and 512 draws per chain in each series. The eight windows after 16, 80, 144, 208, 272, 336, 400 and 464 sweeps all use the same late reference of 64 draws after 4,096 sweeps. They are correlated. The helper compares each early window's endpoints and each chain's most extreme local energy against the verifier as well as the late endpoints. This experiment was selected after observing the slow chain.

**The [16-chain profile failed](344-failed.json).** Two of 271 early checks missed the original tolerance of 1e−7 absolute plus 1e−7 relative. Both were draw zero, on chains 5 and 13 counting from zero. The largest difference was 0.00008057 in Pauli total energy, or 1.57e−7 per site. The late endpoint checks passed. The file includes the two spin configurations, the JAX and C++ local energies, original array hashes and five new verifier checks. The failure is in the independent diagnostic. It does not tell us how the submitted energy was measured.

The [replay](../../library/spin_replay.py) evaluates every draw of the two first 64-draw windows with the packaged JAX state and the verifier Hamiltonian. It omits zero matrix elements, checks the reduced sum against the generic padded estimator on five configurations including both failures and restores duplicates before averaging. It preserves the sampled states, so this checks local energies only. The sampler transitions and all the other windows remain outside this check.

**[All 2,048 local energies were recomputed](344-replay.json).** The [short](344-window-16.csv) and [long](344-window-4096.csv) samples include 2,032 distinct spin patterns. Ten of 1,024 early draws and zero of 1,024 late draws were outside tolerance. The ten early discrepancies occurred on five chains within the first 18 draws. The largest individual change was 1.02e−6 per site. Replacing the local energies shifted the short and long means by only −3.34e−9 and −8.25e−11 per site.

Each row stores a 128-bit hexadecimal mask with site zero at the most significant bit, one for spin up, plus C++ and JAX totals. Divide the totals by 512 to get spin-dot-spin energy per site. The JAX means were −0.48171636 after 16 sweeps and −0.49289823 after 4,096 sweeps. These are matched short windows. The post hoc split shows when the difference occurred.

| Draws, counting from one | Short minus long, per site | Positive chain differences |
|---|---:|---:|
| First 32 | +0.022650 ± 0.007616 | 10/16 |
| Last 32 | −0.000286 ± 0.000377 | 7/16 |
| All 64 | +0.011182 ± 0.003770 | 11/16 |

The errors are standard errors across 16 paired chain means. Dropping any single chain would leave a positive full-window contrast between +0.00925 and +0.01205. All chains were retained. This supports sensitivity to initialization with this sampler even after recomputing its energies. It cannot estimate the bias in an archived NetKet submission or determine a safe shorter warm-up.

For a separate [arithmetic test](../../library/spin_precision.py), use the two saved configurations. Recalculate the determinant for each connected configuration in double and extended precision, then reverse both orbital lists. Reversing both lists preserves the algebraic determinant. Any dependence on this choice measures sensitivity to rounding. The test uses the pinned coupling matrix and the formula in the submitted state. A six-spin unit test compares its component moments with explicit evaluation of the Hamiltonian and its square. This check needs a NumPy build with extra precision in `longdouble`.

[Precision results](344-precision.json) show the absolute change in Pauli totals under that reversal. The condition number is the largest infinity-norm condition number of the component pair matrices across the input and all connected states.

| Chain | Connected exchanges | Largest condition number | 53-bit significand | 64-bit significand |
|---|---:|---:|---:|---:|
| 5 | 228 | 1.03e9 | 7.49e−5 | 9.45e−9 |
| 13 | 214 | 7.53e8 | 4.81e−6 | 1.04e−9 |

The two extended-precision evaluations agree near −186.95232820 and −165.86843950. On these draws the C++ totals differ from their midpoints by +1.06e−5 and +9.81e−6. The JAX differences are −7.00e−5 and +4.18e−5. This supports rounding sensitivity in the projected state. It does not identify which arithmetic operation accounts for each discrepancy or bound the true error. Keep the original tolerance and the failed check.

```bash
# Verify the archived spins and energies, and recalculate the table locally.
python "$INDEX/library/spin_replay.py" --check-archive
# Re-evaluate the archived configurations with the packaged JAX state.
python "$INDEX/library/spin_replay.py" --saved --dir checks/344-saved
# Or sample afresh. Keep this command separate from the offline checks.
# Expect a nonzero exit if an endpoint misses tolerance. Keep both sample directories.
python "$INDEX/library/spin_sensitivity.py" 344 --profile --first-seed 82410344 --dir profile/344
# Run separately on the saved samples.
python "$INDEX/library/spin_replay.py" profile/344 --dir checks/344-jax
# Uses only the archived failing inputs and the pinned checkpoint.
python "$INDEX/library/spin_precision.py"
```

## Spin batching on research-stable 2.6

The first spin sampler can ask for 256 × 16 wavefunction evaluations at once. The [batching option](../../VERIFICATION.md#what-changed-in-26) splits that call into groups of 32 for these experiments. Smaller local-energy chunks alone do not split the proposal calls. The sampling counts and proposal rules are unchanged.

We compiled both proposal sizes and ran the bounded call. At 32 fixed positions per state, we compared its log amplitudes and wrapped phases against individual evaluations. We also ran **one complete parallel-tempering sweep** from a fresh start, including all 4,096 replicas and all site proposals. We checked the final physical replica on every chain against an individual evaluation. [Inputs and measurements](spin_batches.json) include the seeds, weight hashes and software versions. See the [benchmark code](https://github.com/jjoshua2/verifier/blob/401432872cd9e4d9f1a6654582cfa901fca30089/tests/bench_spin_batch.py).

| Checkpoint | Sites | Full call, MB | Batches of 32, MB | One sweep and compilation | Physical chains checked |
|---|---:|---:|---:|---:|---:|
| #183 | 64 | 208.24 | 1.90 | 37.4 s | 256 |
| #343 | 216 | 8,416.07 | 62.86 | 79.1 min | 256 |
| #344 | 128 | 23,657.25 | 184.86 | 86.8 min | 256 |

All 768 physical-chain checks and 96 fixed-position checks passed. The largest absolute error was 1.42e−14 (rounded). The memory columns use decimal MB of temporary buffers estimated by XLA for **one wavefunction call**. They omit compiler memory, sampler state, local energies and other processes. The large call was compiled only. Times came from two logical CPUs per job under shared load and include compilation. These measurements used the prerelease implementation. The #344 run began before the change to the Ising log description. The benchmark code and Heisenberg sampling path match the released version.

Even with this reduction, the full run on a large checkpoint can cost more than the available CPU time. A sweep is not an energy measurement. None of the three counts as completing 4,096 warm-up sweeps or as a second-sampler check. Run the [full protocol](queue.csv) on suitable hardware. Record any batch selection, check both scorecards and keep the seeds if retrying a failed allocation.

To reproduce one benchmark in a clean environment, use the index with verifier 2.6 and FP64. The `--full` launcher retrieves a pinned copy on demand.

```bash
PR=343
D="$(python "$INDEX/library/recheck.py" "$PR" --prepare)"
FULL="$(python "$INDEX/verify.py" --full --path)"
python "$FULL/tests/bench_spin_batch.py" "$D" --batch 32 --seed "$((82420000 + PR))" --sweep
```

## Exact Ising energies and sampling verdicts

**Use #67 to confirm a passing pair. Use #68 to check that a correct energy can still fail the sampler checks.** The two controls are independent of the 44 flagged checkpoints. Both used [research-stable 2.6](https://github.com/jjoshua2/verifier/commit/401432872cd9e4d9f1a6654582cfa901fca30089), the [original #67](../runs/67-strict.json) and [#68](../runs/68-strict.json) seeds, 4,096 real warm-up sweeps per chain and 65,536 draws per sampler. These repetitions add no independent seeds. The first sampler has 256 chains with 16 temperatures and the second has 1,024 chains. No separate reference configuration file was used.

| Checkpoint | Energy per site on each sampler | Verdict | Log-amplitude split R-hat on the second sampler |
|---|---:|---|---:|
| [#67 with batches of 32](spin-control-67.json) | −2.127270558785069 | Passed both, no warnings | 1.00618 |
| [#68 with batches of 32](spin-control-68.json) | −1.0636352793925345 | First warned, second failed | 1.32952 |
| [#68 without batching](spin-control-68-default.json) | −1.0636352793925345 | First warned, second failed | 1.32952 |

Each batched pair checked 92 physical chains across 16 first-sampler blocks and 44 across four second-sampler blocks, counting repeated selections. All differences from individual log-amplitude and phase evaluations were zero. Replaying #68 without batching gave identical energies, uncertainties, gate decisions and diagnostic values. The first sampler warned at R-hat 1.01653. The second sampler failed both R-hat and mobility. Neither failed attempt issued a combined energy. [Version 2.3](../../VERIFICATION.md#what-changed-in-23) restored checks for mixing even when the sampled local energy is constant. The earlier pass on 2.1 skipped those diagnostics.

### Why #68 fails

The [enumeration](../../library/exact_ising_mixing.py) compares the packaged Flax outputs to the checkpoint table on all 256 basis states, constructs the full periodic Ising Hamiltonian and checks its smallest eigenvalue and the norm of the eigenvector residual. Those residuals were 1.12e−14 on [#67](spin-exact-67.json) and 7.36e−15 on [#68](spin-exact-68.json). Use this deterministic evidence for the energies.

For the **second sampler only**, we also built the exact single-flip Metropolis matrix at the stored squared amplitudes. Eight uniformly chosen proposals make one sweep. The scorecard counts changes between successive sweep endpoints. An accepted move followed by a reversal can leave the same endpoint. If $P$ denotes the one-sweep transition matrix and $p$ the normalized probabilities, the probability under stationarity of no endpoint change for 16 sweeps is $\sum_i p_i P_{ii}^{16}$. The final quarter contains exactly 16 such transitions here.

- On #68 the two aligned states carry 87.28% of the probability. The prediction is **226.24 out of 1,024** stationary independent chains with no endpoint change in that window. The central 95% binomial interval is 200–253. The observed 200 is consistent with slow dynamics even after equilibration. The relaxation time from the second eigenvalue is about 795 sweeps. Only 64 draws were retained per chain.
- On #67 the aligned states carry 6.03% of the probability. The predicted count is below 1e−11 chains, and the relaxation time is 1.81 sweeps.
- The two aligned log amplitudes on #68 differ by just 7.02e−12. Ranking distinguishes them because they have different floating-point values. The exact stationary covariance of the population rank scores predicts a bulk split R-hat near 1.334 in the many-chain limit for 64 draws. The raw log amplitudes give about 1.020. These figures explain sensitivity to ranks. They cannot establish equilibration of observed chains or justify weakening either gate.

Reproduce with a fresh directory for each control. The #68 pair commands are expected to return nonzero. Run them separately and keep their summaries.

```bash
python "$INDEX/library/recheck.py" 67 --seeds 19396701 19396702 --spin-batch 32 --dir checks/67
python "$INDEX/library/recheck.py" 68 --seeds 19396801 19396802 --spin-batch 32 --dir checks/68-batched
python "$INDEX/library/recheck.py" 68 --seeds 19396801 19396802 --dir checks/68-default
python "$INDEX/library/exact_ising_mixing.py" 67 --out exact-67.json
python "$INDEX/library/exact_ising_mixing.py" 68 --out exact-68.json
```

## New runs

The initial #39 and #85 pair attempts and spin screens use [research-stable 2.1](https://github.com/jjoshua2/verifier/commit/71ff5a2be62c46ebd2417a82a247acbdadc0601e). The [#64 attempt](64-pair.json) uses [2.2](https://github.com/jjoshua2/verifier/commit/93bfcc4760c29f6d48468a032815febfd22f6ccd) with seeds 98606401 and 98606402. The HEG diagnostics record the build in each run. Each uses the original submitted state and the pinned problem file. The archive removes host names and shortens working paths. These runs omit a separate `--configs` file.

- [Step replays](tuning.csv) and [per-chunk acceptance counts](trajectories.json) compare archived warm-ups under both kernels. Only completed two-seed comparisons are tabulated. All 42 archived steps across the 21 susceptible Q-04 pairs matched the corrected replay exactly. Every old step differed, including both #115 seeds. #98 still fails energy agreement.
- [NetKet windows](netket.csv) and [raw cards](spin_cards.json) use the actual packaged JAX state and the verifier's second sampler. Each window retains 64 draws per chain. Use the same seed and chain count while changing the requested warm-up. This deliberately reproduces the short length on a working sampler. It cannot reconstruct the random stream of an earlier NetKet version. The 16-chain #183 short-minus-long result was −0.000600 per site. Its sign differed from the earlier staged-acceptance test. Both windows warned about chain count, mixing, effective sample size and tails. Four-chain windows fail the chain-count gate by design. Keep their other failures and warnings visible. There is no independent error estimate for a paired difference in these marginal scorecards.
- The [full #39 attempt](39-pair.json) used seeds 98603901 and 98603902. It stopped during memory pressure after 36,864 samples on the first sampler. No score was issued. The [passing 2.2 restart](39-v22-pair.json) used the same seeds, reduced the local-energy batch from 64 to 4 and allowed eight hours per sampler. The [initial #85 attempt](85-pair.json) stopped without a score after 6,144 samples during a memory exhaustion event. The [#85 restart](85-8192-pair.json) kept the seeds 98608501 and 98608502 and raised the chunk size from 128 to 8,192 so that NetKet could split the connected configurations. The first sampler passed. The second stopped after 28,672 samples during memory pressure, so that pair failed. The [2.2 restart for #85](85-v22-pair.json) keeps those seeds and uses a batch size of 4,096. The 2.2 pair passed without warnings. Its first sampler reproduced the earlier completed first measurement in both energy and uncertainty. Count it once. The [#64](64-pair.json) and [#85](85-v22-pair.json) measurements are separate full pairs on closed checkpoints. Discard incomplete measurements.

To reproduce the #183 comparison on the original release, use the index revision [08836dd](https://github.com/jjoshua2/open-problems/tree/08836dd27ce1baea26a7fb7423fb62af8a6fa1ab). Work in a fresh directory.

```bash
D="$(python "$INDEX/library/recheck.py" 183 --prepare)"
for BURN in 16 4096
do
  python "$INDEX/verify.py" score --instance-file "$D/instance.json" \
    --state "jax:$D/state.py:build" --params "$D/params.npz" --second \
    --spin-burn "$BURN" --spin-chains 16 --min-samples 1024 --chunk-size 256 \
    --seed 98618301 --max-hours 2 --out "183-$BURN.json"
done
```

The direct NetKet windows completed on #183, #245, #246 and #325. The latter three used four chains with 256 samples total, chunk size 128 and seed `98600001 + 100 × PR`. The initial #344 short window was killed before it issued a score. The long attempt was interrupted to reduce memory use. The planned direct NetKet windows for #343 and #429 were not run. All three have separate independent repeats above. Record both cards even when they fail. The score command returns 3 on a failed check. Run a full `pair` before using an estimate as evidence of precision.
