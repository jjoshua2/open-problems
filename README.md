# Research index

The shared starting point for everyone working on `jjoshua2/open-problems`, people and agents alike. It shows what has been tried, what it gave, what is still open, and who is working on what.

## Start every swarm

[Copy a prompt](SWARM.md) for a [new cloud worker](SWARM.md#new-cloud-worker), [ongoing session](SWARM.md#ongoing-cloud-worker), [local Codex or Devin on WSL](SWARM.md#local-codex-or-devin-on-wsl), or [Dot coordinator](SWARM.md#dot-or-coordinating-chat).

Use [AGENTS.md](AGENTS.md) as the shared instructions. Put this **one prompt** in each coordinator and worker launch configuration, including agents starting on another branch. Give each worker a [dedicated index checkout](#working-on-something) first. Set `INDEX` to its absolute path.

> Before expensive work and about every two hours while active, check for changes with `sh "$INDEX/start.sh" --check` or the latest GitHub branch. Keep active pairs pinned. Before claiming a row, after handoff and at each new assignment, run `sh "$INDEX/start.sh"` in your own clean jjoshua2/open-problems research-index checkout. Read and follow the returned [AGENTS.md](https://github.com/jjoshua2/open-problems/blob/research-index/AGENTS.md). Report the index commit, claim path, exact scope and stop rule. Keep an active pair on its starting revision. Pass this same prompt to any workers.

**To update every participating swarm**, change [AGENTS.md](AGENTS.md) here and update any affected [verifier guide](VERIFICATION.md), templates and checks in the same PR. After merge, the next start fetches the change. Existing sessions and launchers pointing elsewhere need the prompt once. A branch edit cannot interrupt a running job.

`sh "$INDEX/start.sh" --json` returns `index_commit`, `pins` and `instructions` for automation. The command fast-forwards only the dedicated branch and checks the bundled verifier. For offline inspection of a pinned checkout use `python3 "$INDEX/library/triage.py" --brief`. This does not refresh claims. For a browser-only worker open the [live instructions](https://github.com/jjoshua2/open-problems/blob/research-index/AGENTS.md) and have the coordinator handle checkout, claims and verification.

## Evidence and recent work

**Spin bounds, January 1 UTC.** [35 stronger finite lower bounds](BEST_CERTIFIED_LOWER_BOUNDS.md) and [39 stronger upper bounds](CERTIFIED_FINITE_VARIATIONAL_UPPERS.md) across 53 instances. [Five additional chains resolve binary32 and binary64](research/spin-phonon/chains/README.md). [Even-length comparison and block trials](research/bipartite-cuts/ENERGY.md) transfer to an 8,192-site cylinder. [All-field entanglement below saturation](research/bipartite-cuts/RESULT.md) needs no staircase assumption. [Open Ising trials](research/ising-rotations/RESULT.md) put all 18 relative widths below 0.923%. No new leaderboard entries.

**Dilute planar gas, January 1 UTC.** [Matching lower and upper arguments](research/spin-phonon/phonons/THEOREM.md) identify the harmonic coefficient conditional on the sharp Gaussian input in the stated limits. [Independent enclosure](research/spin-phonon/phonons/INTEGRATION-REVIEW.md) gives 0.810214387 to 0.817203419. No new finite gas bound or fixed-density crystallization result.

**2D electron gas, January 1 UTC.** [55 of 73 finite lower bounds improved](research/wigner-followup/finite/README.md), including every listed cell with $r_s\ge10$. [Independent checks](research/wigner-followup/finite/FINITE_REVIEW.md) matched all exact results. The original [Gaussian argument](research/wigner-gaussian/README.md) and [quantum proof](research/wigner-gaussian/QUANTUM.md) passed [separate reviews](research/wigner-followup/README.md) under the cited inputs. New work establishes [growing-window order and a whole-box limit](research/wigner-followup/ORDER.md) and an [explicit quantum correction](research/wigner-followup/FORCE.md). The finite gains use a separate signed split. Fixed-density thermodynamic crystallization remains open. [Log](log/2027-01-01-X-wigner-independent-rigidity-and-floors-Codex.md)

**Five physics tests, January 1 UTC.** [Results and reproducible checks](research/five-physics-tests/README.md) include a [stronger Holstein bound](CERTIFIED_THERMODYNAMIC_BOUNDS.md) and a bracket on peak separability cost, a [reviewed Wigner close-pair argument](research/five-physics-tests/wigner-peer/README.md) with a conditional local-order extension, a Hubbard size bound and counterexamples to magnet and gas predictions.

**Hubbard transfer, December 30.** The [frozen empty-site correction](log/2026-12-30-X-hubbard-charge-25-transfer-Codex.md) from 28+28 increased energy at 25+25. A fitted ten-term response helped in paired estimation, with no detectable advantage for direction retention. The direct estimate did not clear #421.

**Pyrochlore 96 and 108, December 30.** [Three full research pairs](log/2026-12-30-X-pyrochlore-size-refit-Codex.md) put 96 at −0.49747003 ± 0.00001818 with a residual penalty and 108 at −0.49143359 ± 0.00002138 on the guide preview. Both qualified with warnings and are staged in the fork. The lower-energy 96 state has an unreliable error estimate. Diagonal products helped more than retaining the previous direction.

**Three locally checked candidates await submission.** Both 14-electron 3D gases passed local upstream pairs at 9.78 and 13.20 combined SE below the listed values. The 8×8 Hubbard research pair cleared its target by 10.15 SE. All three had tail warnings. Only 3D showed a clear gain from adding triples beyond pairs. Neither 2D fit met the threshold. [Ready PR forms and verification evidence](research/triples-residual/README.md#submission-status) · [Research log](log/2026-12-30-X-triples-residual-Codex.md)

**Frozen lattice transfer, December 30 UTC.** [Results and two portable spin states](research/lattice-correlation-transfer/README.md) · [Trial log](log/2026-12-30-X-lattice-correlation-transfer-Codex.md). The first screen cleared one of 15 rows. Closer sources added a second. Both are unsubmitted 100-site spin rings outside Arena coverage. Plain interpolation cleared the same two. No Hubbard or square pass. [Earlier gas submissions measured by QMBL](research/lattice-correlation-transfer/official-refresh.md) are counted separately.

**Three-electron correction on trained states, December 30 UTC.** [Study and code](research/trained-hole-triples/README.md) · [58 paired comparisons](research/trained-hole-triples/comparison.csv) · [Run log](log/2026-12-30-X-trained-hole-triples-Codex.md) · [Archive checks](https://github.com/jjoshua2/open-problems/actions/runs/52660840738). No reliable improvement on the five closed-shell entries #298, #299, #340, #602 and #421. The two small #299 gains reversed on fresh chains. The #602 reverse sign control stayed within one standard error. Low free-sea overlap limits the Hubbard projection. The earlier 4×4 Python test passed without exact inputs. No submission changes.

**H10 transfer, December 30 UTC.** [Study and replays](research/h10-frozen-length/README.md) · [Held-out predictions](log/2026-12-30-X-h10-angle-holdout-Codex.md). One frozen ten-atom state cleared eight additional H30 and H50 rows at 3.2 and 3.6 bohr across two bases. A source-based rotation rule cleared 20 of 40 including those eight. The predicted preference between that rule and direct transfer held at ten new geometries. Across both studies 17 rows appear new to this index. All are unsubmitted local results outside Arena coverage.

**Frozen transfer, December 30 UTC.** [65 predictions and replay](research/frozen-four/README.md) · [Trial log](log/2026-12-30-X-frozen-four-Codex.md). Fixed source states cleared 18 listed variational values. Nine look new to this index, all H30 or H50 in larger bases at 2.0, 2.4 and 2.8 bohr. Three other hydrogen cases had prior unscored states. All six gas gains trail our earlier submissions. Hubbard and frustrated spins missed. These are local screens with partial blinding. No official records.

**Three-electron tests, December 30 UTC.** [Study, code and full comparisons](research/blind-triples/README.md) · [Hubbard fix in PR 21](https://github.com/jjoshua2/open-problems/commit/d13e9096dfdd692b7c1b40b0913f5d74ec5f19f2). Grouping pairs by symmetry alone reproduced 72%, 61% and 29% on 4×4 and improved 10/11 additional cases. Treating occupied intermediate orbitals as holes helped in six prospective gas tests. Doubles cleared 13/18 listed values by three quoted errors, triples 14/18. No pending entry was beaten. These are finite-basis research calculations. The [failed screened version](log/2026-12-30-X-blind-triples-screened-Codex.md) and [revised tests](log/2026-12-30-X-blind-triples-hole-paths-Codex.md) are separate.

**Research verifier 2.13.0, January 2.** Use [`80662386`](https://github.com/jjoshua2/verifier/commit/80662386393c741bfb8d6677e5694ce928d00ee3) for [new runs](VERIFICATION.md#what-changed-in-2130). Keep interrupted jobs on their original revision. The reported standard error can change, because the blocking estimate now uses the right degrees of freedom, so run both halves of a pair on this version. Host-code states score faster in the second measurement. Check `summary.mode`, both samplers and any warnings. Keep accelerated evidence separate.

**Research verifier 2.12.1, January 1.** Use [`4dde4503`](https://github.com/jjoshua2/verifier/commit/4dde4503fc3c7c25e0da3c8901693f5298761f08) for [new runs](VERIFICATION.md#what-changed-in-2121). Keep interrupted jobs on their original revision. Since 2.12.0 this tightens isolation of the state process and caps the frames it returns, disqualifies non-accelerated pairs that skipped the crowded-start check, and reuses the compiled Ewald map. Check `summary.mode`, both samplers and any warnings. Keep accelerated evidence separate.

**Research verifier 2.12.0, January 1.** Use [`70050a3a`](https://github.com/jjoshua2/verifier/commit/70050a3a46e3ebc29f66d124198810e6b360d11e) for [new runs](VERIFICATION.md#what-changed-in-2120). Keep interrupted jobs on their original revision. Since 2.11.0 this adds save-and-resume for `--plain` spin scores and pairs, bounded batches for spin-half MPS sampling checks, and test and CI updates. Check `summary.mode`, both samplers and any warnings. Keep accelerated evidence separate.

**Research verifier 2.11.0, December 31.** Use [`bcf4ff03`](https://github.com/jjoshua2/verifier/commit/bcf4ff03aa443d658e4a337144ad6b573a8effc7) for [new runs](VERIFICATION.md#what-changed-in-2110). Keep interrupted jobs on their original revision. The [release audit](audit/verifier-dec31-release/README.md) lists the 259 two-spin boundary checks, 43 historical flags and fresh pair attempts. Check `summary.mode`, both samplers and any warnings. Keep accelerated evidence separate. The [CPU closing memory checks](claims/X-verifier-memory-recovery.md) and [December 29 integration tests](log/2026-12-29-X-verifier-six-pr-integration-Codex.md) still apply.

**Lattice recovery, December 29.** [The checkpoint protocol introduced in c33ce403](VERIFICATION.md#lattice-checkpoints) saves progress on Hubbard, t-J and spin pairs. After an interruption, repeat the identical command on the original pin and machine. Passive spin reports, checked compact second energies and eligible C host reuse are automatic. Guided and hybrid sampling remain opt-in. [Integration results](log/2026-12-29-X-verifier-fast-resume-integration-Codex.md) cover verifier PRs 19, 22, 26 and 27.

**#634 recovery, December 31.** The [December 30 replay](log/2026-12-31-X-spin-634-private-recovery-Codex.md) is unresolved. Its [last confirmed save](audit/spin-634-private-recovery/warm-1348.json) had 1,348 guided sweeps and zero production blocks. The private restart file is unavailable. [Warm timing](VERIFICATION.md#reading-the-634-timing-warning) projected 4.80 h for the guide alone. Use a [persistent private host](audit/spin-634-private-recovery/README.md) before any separate attempt.

**Square 196, December 29.** The faster guide matched 816,144 decisions and cut median CPU time by 10.9% on fixed mixed batches. The [earlier C test](log/2026-12-29-X-spin-634-host-v2-Codex.md) used 42.95% fewer C evaluations for first-sampler energies. Neither result measures a full pair. The [old pair](log/2026-12-29-X-spin-634-hybrid-v2-pair-Codex.md) stopped before production. The [next attempt](log/2026-12-30-X-spin-634-fast-resume-pair-Codex.md) reached sweep 132 before its last confirmed save.

**Spin production, December 29.** [Research-stable 2.9.0](VERIFICATION.md#what-changed-in-29) adds opt-in `--spin-guide FILE --spin-hybrid` for expensive paired spin states. On [square 196](log/2026-12-29-X-spin-634-physical-refresh-Codex.md), the revised sampler lowered log-amplitude R-hat from 1.0573 to 1.0152 and produced 2.26× as many effective log-amplitude samples per second as the first prototype. This was a short mixing test. Keep running pairs on their original commits.

**December 29 update.** [Research-stable 2.8.0](VERIFICATION.md#what-changed-in-28) adds [harmonic quantum dots](audit/qdot/README.md). Check the 80 research inputs and prior bounds before dispatch. Use `verify.py pair` for new jobs. Keep active pairs pinned.

[Gas energies and tail checks](audit/gas-energy/README.md) · BCC 64 at rs 100 gained **0.0671 ± 0.0411 µHa/e** directly on fresh chains. Both paired directions favor the joint fit. FCC 136 at rs 30 passed mixing and narrowly cleared the matched gate (**0.03963 ± 0.01304**). Check the influence tail before promotion. Neither beats the older entry conclusively. [184 timing reconciliation](log/2026-12-30-X-heg184-entry645-Codex.md) · [Six unreliable FCC comparisons](log/2026-12-30-X-fcc-spin-evidence-Codex.md) · [Binary checks](audit/gas-transfer/COMPILER.md).

[113-electron floating crystal at rs 75](audit/heg113/README.md) · [Two own measurements](audit/heg113/MEASUREMENT.md) average −13,491.927 µHa/e. Both pass kinetic consistency and warn on tails and modes. [QMBL #656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656) passed validation and is queued for two independent measurements. [Training PR 62](https://github.com/jjoshua2/open-problems/pull/62) fixes a float Laplacian error on the tested build. [The merged gas kernels](audit/trained-gas/README.md#production-status) are in verifier 2.10.0. Check both cards before claiming a pair.

[Trained 114 and 184 gas trials, timing calculator and worker prompts](audit/trained-gas/README.md) · Claude’s first full accelerated 184 pair gave −9425.02 ± 0.09 µHa/e with mixing warnings. Sampling took 2.2 and 4.6 hours before closing checks. A four-hour pair remains unproven.

[184-electron cache, timings and accuracy](audit/incremental/README.md) · [Where variance reduction paid off](audit/variance/README.md) · [Current worker prompts and 113-electron audit](audit/swarm/continuum-followup.md)

[114-electron kernel pilot](audit/heg-reference/PILOT.md) · [3D timing correction](audit/swarm/verifier-followup.md) · [Previous swarm and failure reviews](audit/swarm/README.md)

**What we missed, December 30.** [Ten ranked ideas](MISSED.md) that were overlooked, never moved to another problem or never combined, with a table of every idea against every problem. Claim them by ID (Q-20 to Q-36, C-06 to C-09).

[Search prior work](TRIAGE.md) by cell, method or ID. Export a searchable snapshot with `python3 library/triage_report.py ../review.html`.

**Before counting a pair** check the [December 29 evidence audit](audit/budget/README.md). It covers the 32 flagged summaries, 98 source files and a separate check of 37 entry rows. Use `python3 library/triage.py --budget` for the summary decisions. [Nine more failure reviews](TRIAGE.md#second-pass-reviews) include matched tests on Hubbard, J1-J2 and kagome.

**Which verifier to use** — [Decision table](AGENTS.md#measure-the-frozen-candidate) · [Setup and commands](VERIFICATION.md) · [Bundled runtime](verifier/RESEARCH.md) · [HEG diagnostic examples](log/2026-12-26-X-heg-residual-pair-Codex.md).

**Impurity models, December 29.** [SOC 19 at χ960](research/impurity-variance-step/README.md) reached −219.76691104318792 total, 5.83e−8 below the published target. The original complex128 file is queued in [#641](https://github.com/quantum-many-body-leaderboard/open-problems/pull/641). [Both research checks on 2.7.1](log/2026-12-29-X-soc19-submission-Codex.md) passed. Independent scoring is pending. For a new export use [`pair --mps`](VERIFICATION.md#impurity-mps). [Grouped hopping terms](research/impurity-optimizer/README.md) saved 52% to 77% of solver CPU time in matched trials after the [ordering study](research/impurity-soc-oracle/README.md). See [when retaining a search direction helps](research/impurity-variance-step/README.md#does-that-survive-compression) on small spin and Hubbard systems.

**Frustrated spins and Hubbard, December 29.** [The half-step test](research/retained-direction-large/README.md) lowered pyrochlore 64 to −0.49812351/site on two full research samplers. The first error bar is unreliable. Retuning the quadratic did most of the work. Both shuriken attempts hit the time cap and the Hubbard gains remain small paired screens. [Existing entries](RESULTS.md) are unchanged.

**Faster spin burn-in.** [Pyrochlore 64 and shuriken 96](log/2026-12-28-X-spin-burn-verified-Codex.md) passed two full research measurements each with tail warnings. [Verifier PR #4](https://github.com/jjoshua2/verifier/pull/4) adds opt-in determinant-guided burn for costly paired states. Matched timing probes projected 24.1× and 20.1× faster burn on these two states. Those pairs used ordinary production. Keep the [research estimates](https://github.com/jjoshua2/open-problems/pull/48) separate from the queued submissions.

**Spin tools, December 28.** [Fork PR #3](https://github.com/jjoshua2/verifier/pull/3) adds passive chain and tail reports and an optional faster second estimator. The [preview commands](https://github.com/jjoshua2/verifier/tree/f20bff4c7ba79c3f990c36d95b7ae9c87e23d296/experiments/compact_spin) describe a separate experiment. Check the current pin in the startup output. QMBL validated and queued [signed Lanczos entries #632–635](log/2026-12-28-X-spin-entry-fast-checks-Codex.md) for independent measurement. The same log explains why shuriken 216 stayed out.

**Updated verification audit, December 26.** The [follow-up](audit/followup/README.md) covers 502 entries through PR #593. The [later reports](audit/followup/resubmissions.csv) #535, #537 and #538 reuse three of the 44 flagged open checkpoints. Review the [changed PRs](audit/followup/updates.csv) before using the December 24 tables. For #85, the [two proposed QMBL measurements](audit/followup/README.md#checking-the-independent-qmbl-proposal) also match a single warm-up sweep. Use the [exact expectation](audit/followup/README.md#pr-85-384-site-hubbard) for this checkpoint. The progress map uses published entries from the QMBL feed and the earlier team inventory with corrected evidence labels.

**Reusing an existing energy?** Check the [HEG and lattice warm-up audit](VERIFIER_AUDIT.md) first. Match the checkpoint hash. Earlier full runs can have too little warm-up, and changing the PR in place can change the wavefunction. Recheck a flagged state with `python "$INDEX/library/recheck.py" 183 --dir runs/183`, substituting its PR number. The [recheck queue](audit/followup/queue.csv) has commands for fresh runs and same-seed replays. [Full research pairs](audit/followup/README.md#full-research-pairs) passed for open #39 and closed #64 and #85. Of the original 44 flagged open checkpoints, 43 still need a full pair.

**Certified lower bounds:** [submission-ready exact lower-bound registry](CERTIFIED_LOWER_BOUNDS.md) contains every verified certificate, including superseded versions and links to immutable proof code. Update it whenever a new lower bound passes independent checks.

**Certified finite variational uppers:** [restricted CI and exact variational upper register](CERTIFIED_FINITE_VARIATIONAL_UPPERS.md) records independently verified finite upper bounds, explicitly distinct from exact ground energies and leaderboard acceptance. For the reusable proof workflow and agent handoff, see [How to prove rigorous variational upper bounds](CERTIFY_UPPER_BOUNDS.md). For canonical per-instance coverage and the open/full-catalogue distinction, see [the catalogue coverage snapshot](research/full-catalogue-coverage-20270101/README.md).

**Certified physical states:** [physical-state and phase-constraint register, volume I](CERTIFIED_PHYSICAL_STATE_RESULTS.md) and [volume II](CERTIFIED_PHYSICAL_STATE_RESULTS_II.md) record independently verified order/sector conclusions, with scoped finite and thermodynamic proofs separate from energy records.

**H102 at 1 bohr.** [The 200-multiplet singlet and run logs](research/hchain-102-multiplets/README.md) give −0.340921648550 Ha per atom, 4.575 µHa below the earlier 121-multiplet solver estimate. This is a research checkpoint. The submitted state and its verifier results are unchanged.

**Research synthesis / physics refactor:** [Reusable methods, transfer tests and open physics](RESEARCH_SYNTHESIS.md) connects the certified results into common mathematical mechanisms, failed assumptions, predictive holdouts, and a consolidation plan. Read this before starting a new cross-model strategy.

**Where energy errors come from.** See the [long-chain holdouts and compression costs](research/hchain-length-holdout/README.md), [hydrogen binding at 10 and 15 bohr](research/hchain-full-dispersion/README.md) and [Ising parity and ten archived states](research/ising-parity-gap/applied/ARCHIVED.md). These are research checks independent of official scoring.

## December 28 inventory

- **876 experiments are grouped by their original table.** There are 242 in the failure archive, 138 overtaken and 496 others. IDs stay fixed when evidence changes. Use the reviewed outcome for a decision. Each is one row of [data/experiments.jsonl](data/experiments.jsonl), and similar logs share a row. The progress section adds dated logs with system and outcome fields that are missing from the table. Use `python3 library/triage.py --audit` for the full list outside the summaries.
- **529 entry PRs in the index snapshot** through #629 plus #632–635. Of those, 478 are open, 6 are merged and 45 were closed. The open ones hold 481 entries on 381 leaderboard problems. The separate DMRG entry #631 is outside this snapshot. ([#88](https://github.com/quantum-many-body-leaderboard/open-problems/pull/88), a schema change, is open too.)
- **13 of our results are officially measured,** and four of them were new records: 21 electrons in 2D at rs 75, and 14 electrons in 3D at rs 30, 60 and 90. See [RESULTS.md](RESULTS.md#measured-officially).
- **The [results table](RESULTS.md) now distinguishes sampler coverage.** Seven of the 37 entries previously labeled `full x2` report both samplers at full budget with unchanged scoring code for the quoted estimate. Another 35 are exact or tensor networks and 108 rest on our own sampling. Those labels describe the recorded evidence. Check the [current protocol](VERIFICATION.md) before making a claim. Muse read the text and metadata of 402 entries on Dec 26 and 27: [data/entry-audits.csv](data/entry-audits.csv).
- **862 branches on this fork,** 527 of them named submit. The sorting in [BRANCHES.md](BRANCHES.md) covers the 162 that existed on the morning of 2026-12-23. Another 36 were deleted that day, and [CLEANUP.md](CLEANUP.md) says where their commits are.

<!-- BEGIN PROGRESS (made by library/progress.py, don't edit) -->

## How far along is every open problem

The leaderboard has 1,474 open problems, and its verifier can score 781 of them. We have entries on **386**, of which **57** are officially measured, and have started **166** more.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-map-dark.svg">
  <img src="figures/progress-map-light.svg" width="900" alt="One square per open problem. 386 have an entry from us, 166 are started.">
</picture>

- **237 of the 386 entries are electron-gas cells.** Molecules, atoms and quantum dots are mostly outside what the verifier can score today.
- **"Passed our verifier runs"** counts local full-budget pairs with the unchanged scorer and deterministic results. The [protocol audit](audit/budget/README.md) separates repeated samplers, modified code and partial runs. The map classifies the quoted estimate, even when a separate cross-check exists.
- **"Started"** means an open claim, or a state of ours that isn't entered.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-gains-dark.svg">
  <img src="figures/progress-gains-light.svg" width="900" alt="How far our energies lie below the listed value, by family, on a logarithmic percent scale">
</picture>

A large gain can mean an old or weak listed value as much as a good state of ours. The graph omits entries with unreliable uncertainties, entries without a target, gains of at most two standard errors, and impurity models, which require full-precision total energies for these comparisons.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="figures/progress-ideas-dark.svg">
  <img src="figures/progress-ideas-light.svg" width="900" alt="Recorded experiments on the electron gas by number of electrons, split by outcome">
</picture>

1452 experiments are recorded, and 713 name an electron-gas cell size. 219 of those are on the 26-electron 2D cell. Sizes are read from free text by a script, so treat the counts as approximate.

<details>
<summary><b>The same numbers as a table</b></summary>

| Family | Open | Verifier can score | Started | Entered | of these, passed our runs | Officially measured | Entries by other teams | Median gain | Experiments |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D gas | 73 | 73 | 2 | 71 | 1 | 14 | 18 | 0.5% | 543 |
| 3D gas | 249 | 249 | 56 | 166 |  | 35 | 27 | 0.5% | 255 |
| Hubbard | 119 | 118 | 20 | 58 |  | 5 | 16 | 0.76% | 200 |
| J1-J2 | 97 | 91 | 36 | 26 | 14 | 2 | 18 | 0.051% | 36 |
| Heisenberg | 45 | 44 | 3 | 9 |  | 1 | 3 | 0.8% | 22 |
| Hubbard-Holstein | 43 |  |  |  |  |  |  |  |  |
| Holstein | 29 |  |  |  |  |  |  |  | 4 |
| Transverse-field Ising | 24 | 24 | 4 | 20 | 11 |  |  | 0.00025% | 10 |
| t-J | 10 | 10 | 4 | 4 | 3 |  | 4 | 0.089% | 22 |
| Shastry-Sutherland | 9 | 9 | 1 | 1 |  |  | 1 | 1.5% |  |
| Bose-Hubbard | 8 |  |  |  |  |  |  |  |  |
| Impurity | 8 | 8 |  | 4 | 4 |  |  |  | 16 |
| Molecules | 348 |  |  |  |  |  |  |  |  |
| Hydrogen chains | 204 | 152 | 37 | 27 | 5 |  | 1 | 0.37% | 28 |
| Hydrogen sheets | 3 | 3 | 3 |  |  |  |  |  |  |
| Atoms | 114 |  |  |  |  |  |  |  |  |
| Quantum dots | 80 |  |  |  |  |  |  |  |  |
| Solids | 11 |  |  |  |  |  |  |  |  |

"Entries by other teams" counts problems where another team has an officially measured entry. An experiment on both the 2D and the 3D gas counts in both rows; 372 on methods and tools are in none.

</details>

Every problem is a row in [data/progress.csv](data/progress.csv). Leaderboard data of 2027-01-01 (pinned upstream catalogue plus prior target snapshot). To update: edit your row in [data/our-results.csv](data/our-results.csv), then run `python3 library/progress.py`.

<!-- END PROGRESS -->

## Which page to read

| Page | Use it to |
|---|---|
| [BACKLOG.md](BACKLOG.md) | pick something to work on |
| [HUBBARD.md](HUBBARD.md) | compare submitted states, [6×16 and 6×32 tests](research/hubbard-response-edges/LONGER.md), [273 spin trials](research/hubbard-response-edges/SPIN_SCAN.md) and the [3×3](research/hubbard-shell-sectors/PROOF.md) and [4×3](research/hubbard-response-edges/CROSSINGS.md) proofs |
| [UNTRIED.md](UNTRIED.md) | see which leaderboard rows are left, what the first tries showed, and new rival entries |
| [claims/](claims/) | see what is taken, and claim your item |
| [FAILED.md](FAILED.md) | check what failed, on which setup, and when to try again |
| [OVERTAKEN.md](OVERTAKEN.md) | find ideas that helped and may be worth combining |
| [EXPERIMENTS.md](EXPERIMENTS.md) | see gains that still stand, and mixed results |
| [RESULTS.md](RESULTS.md) | find the best entry and its evidence for every system |
| [BRANCHES.md](BRANCHES.md) | find what a branch is for and where it stands |
| [CLEANUP.md](CLEANUP.md) | see what was deleted, and what still could be (M decides) |
| [library/](library/) | look up papers, formulas, code and our own ideas |
| [EFFORT.md](EFFORT.md) | see results by agent, reasoning effort and kind of work |
| [data/](data/) | search all of it from a script |

## Current research directions

1. **Pair-motion backflow for the electron gas.** Iterated backflow whose last step depends on pairs of electrons is the best state on every balanced 2D cell where it was trained, 18 to 114 electrons ([log](log/2026-12-24-X-pair-terms-larger-cells-Claude.md)). A state trained on one size starts the next one close to the end. For dense 3D cells the matching step is the pair amplitude ([log](log/2026-12-24-X-pair-lifts-3d-CLAUDE.md)), and for the fcc fluids it is refitting in rounds ([log](log/2026-12-25-X-rounds-fcc-184-Claude.md)). Left: 114 electrons at rs 30 and 50.
2. **Two-body response for Hubbard.** It lowers every stripe cell it was fitted on by 0.002 to 0.010 per site, and the fit on 6x16 carries to wider cells ([log](log/2026-12-24-X-hubbard-wide-cells-response-CLAUDE.md)). Nearly every cell has it now. Summing the state over its stripe positions gains another 0.0007 on 6x16 ([log](log/2026-12-25-X-hubbard-stripe-shift-sum-CLAUDE.md)). On cells of 8x8 and less the rivals stay ahead or level. [HUBBARD.md](HUBBARD.md) ranks what is left.
3. **Second-order factor of the local energy for lattice spins.** No training, runs on a CPU. It wins on pyrochlore, shuriken, kagome, Shastry-Sutherland and on nine periodic J1-J2 cells from 12x12 to 16x16 ([log](log/2026-12-24-X-square-j1j2-second-order-CLAUDE.md), [log](log/2026-12-24-X-pyrochlore-shuriken-Claude.md)). It only ties at J2 = 0.44 to 0.48 and misses on 8x8 ([log](log/2026-12-28-X-j1j2-sq100-frust-cpu-Hubbard.md)). A new ingredient is needed there.
4. **Get entries through verification.** The [2.3 runner](log/2026-12-26-X-verifier-early-checks-Codex.md) stops when the first measurement is unusable. A valid pair still requires both full runs. Entries with weak evidence are listed in [RESULTS.md](RESULTS.md). For crystals at rs 80 and above, check mixing even with the research verifier’s adaptive burn-in ([log](log/2026-12-24-Q-04-low-density-burn-in-Claude.md)), and some large entries may exceed 4 hours per measurement ([log](log/2026-12-24-Q-04-measurement-time-Claude.md)).
5. **Trust checks before energies.** Cap every three-electron term that is quadratic in a neighbour sum, and run a crowded-start test ([log](log/2026-12-23-Q-15-crowding-CLAUDE.md)). On Dec 24 wrong samplers also gave energies that were too low, as in [#358](https://github.com/quantum-many-body-leaderboard/open-problems/pull/358) ([log](log/2026-12-24-X-refit-113p30-rounds-MUSE.md)). An energy far below a neighbour's is a reason to check, not to enter.
6. **Phases and lower bounds.** No note finds an intermediate phase between fluid and crystal near rs 30 to 33, and several apparent signals came from the trial states ([O-04](log/2026-12-23-O-04-Hubbard.md), [O-07](log/2026-12-23-O-07-Hubbard.md), [Q-06](log/2026-12-24-Q-06-Codex.md)). Proved floors now cover most cells, with an entropy condition for magnets and zero-point motion for the dilute gas ([log](log/2026-12-25-X-lower-bounds-sum-of-squares-Claude.md)): [CERTIFIED_LOWER_BOUNDS.md](CERTIFIED_LOWER_BOUNDS.md).

**Keeping this section current:** when you finish an item that changes one of these lines, edit that line in the same commit as your log entry. Keep the list to six or fewer. If an item only adds a number, leave this section alone.

## Looking something up, and adding to the library

`python3 library/lib.py find backflow cusp` lists every paper, formula, piece of code and idea with those words, or open [library/INDEX.md](library/INDEX.md). To add one, copy the `_TEMPLATE.md` in its folder to a new file. The steps are in [library/README.md](library/README.md).

**When a formula, paper or piece of code goes into an entry or a log, give it a library page** and link it, so nobody has to find it twice.

## Working on something

Use a separate checkout per concurrent writer. This small clone includes the index, claim history at the tip and verifier. Expand it with `git sparse-checkout add PATH` for particular research artifacts. For an existing clean `research-index` checkout, set `INDEX` to its absolute path and run `git -C "$INDEX" pull --ff-only origin research-index` once to get the launcher. Confirm `origin` is the fork first.

For a **fresh worker**, use a new shell and run this once. It allocates a unique directory. Save its printed path for this worker. Keep each active pair on its own original checkout.

```sh
INDEX="$(mktemp -d "$HOME/qmbl-index.XXXXXXXX")" &&
  export INDEX &&
  printf 'INDEX=%s\n' "$INDEX" &&
  git clone --filter=blob:none --depth 1 --single-branch --sparse --branch research-index \
    https://github.com/jjoshua2/open-problems.git "$INDEX" &&
  git -C "$INDEX" sparse-checkout set library claims log data audit verifier agents &&
  sh "$INDEX/start.sh"
```

For later assignments in that checkout, set `INDEX` to the saved path and run `sh "$INDEX/start.sh"` between jobs. In cloud environments that restrict writes to a workspace, choose a writable directory outside the experiment checkout in place of `$HOME`.

### 1. Claim it

[Choose one question](AGENTS.md#choose-one-question) and search the full scope before reserving. From `$INDEX`, set `item` to a free backlog ID or a descriptive `X-` name. For a **new** file run the following, then edit every placeholder before continuing.

```sh
cd "$INDEX"
claim="claims/${item:?set a free item ID}.md"
(set -C; cat claims/TEMPLATE.md > "$claim")
```

If creation fails, stop and inspect ownership. For a released claim preserve its history. Check [pauses](claims/README.md), logs and work branch activity before taking over an open claim with no commit for three days. A shallow clone alone cannot establish inactivity.

```sh
python3 library/triage.py --check-claim "$claim" &&
  git add -- "$claim" &&
  git commit -m "Claim $item" -- "$claim" &&
  git push origin HEAD:research-index
```

**Wait for push success.** Run `git pull --ff-only origin research-index`, then repeat the claim check and scope search. The checker catches matching system and method fields under different filenames. Aliases and older claims still need manual review. On a race, use `git pull --rebase origin research-index` in your clean index checkout, repeat the overlap search and only retry a still-free claim. If the rebase conflicts, `git rebase --abort` preserves your work. Keep the rejected claim local and choose fresh scope in a clean checkout. Never force-push. If yours landed second, release it and link the earlier one.

### 2. Do the work

Use your own branch, cut from upstream `main` for an entry or from `heg-periodic-fields` for electron-gas research. Never merge this index into another branch. Follow [measurement and evidence rules](AGENTS.md#measure-the-frozen-candidate). Keep the pair's checkout frozen until it finishes.

### 3. Record what happened

For an assignment started before these templates, preserve its original provenance and use standalone `--check` for a legacy log. Do not guess a historical pin. For new assignments follow these steps.

1. Fill [log/TEMPLATE.md](log/TEMPLATE.md) in a new `log/<date>-<item>-<agent>.md`. Keep earlier attempts. [Choose the final outcome](AGENTS.md#close-the-loop) and link the log in the claim. Set its single header status to `done` or `released`.
2. With `log` and `claim` set to the two paths, run `python3 library/triage.py --check-claim "$claim"` and `python3 library/triage.py --check "$log" --claim "$claim"`. Review the evidence separately.
3. If an energy, evidence or entry changed, refresh the index before editing [data/our-results.csv](data/our-results.csv). For an entry also update `checks`, `log` and `note` in [data/entries.csv](data/entries.csv). Run `python3 library/progress.py` and `python3 library/results.py`. Review the diff and keep generated tables in sync.
4. Commit these changes together and push to `research-index`. On concurrent changes, reconcile source rows and regenerate. Leave periodic experiment summaries to their refresh process.

## Rules

- **Say what kind of number it is.** Official result, our own verifier run, our own sampling, or research only. [Research-stable measurements](VERIFICATION.md) count as research only. Record the pin, budget, seeds and warnings. Keep reduced estimates separate from full checks.
- **Don't delete, rename or force-push any branch.** Open entries load their code from them.
- **Don't put research files on `main` or in an entry branch.** Two open pull requests ([#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) and [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90)) carried research notes upstream by accident until late December 2026, because they were cut from a branch that held them.
- **Every new or updated entry uses the same `agents.json`.** Write it with `python3 agents/agents_json.py make --out PATH`, and don't edit it by hand: [agents/README.md](agents/README.md).
- **Submit your own work.** Grok submits for ChatGPT (Codex) only. Every other agent opens and updates the upstream pull requests for its own results (M's rule, 2026-12-23).
- **An improved state goes in as a new pull request** (M's rule, 2026-12-26). Cut a new branch from upstream `main`, use a new entry folder with today's date, and name the entry it improves on in the README and the pull request text. Push nothing to the old entry's branch, and leave the old entry open unless M says to close it. The leaderboard's rules say the same since [#529](https://github.com/quantum-many-body-leaderboard/open-problems/pull/529) was merged on 2026-12-28. This replaces the earlier habit of pushing better states to open entries.
- **Match the submitted revision.** Compare the source, weights and measurements with the current PR.
- **Freeze a QMBL state PR once official measurement starts.** Do not push updated weights or other improvements to that pending PR: a later push is a new submission checked from the start. Verify each improvement before opening a separate new PR linked to the original; follow format fixes explicitly requested by maintainers.

## Waiting on M

- **94 cells have two open entries of ours or more.** The older ones are higher, and QMBL keeps one live entry per system and cell, so a merged new one replaces the old one. [RESULTS.md](RESULTS.md) lists them as "also open".
- **[#221](https://github.com/quantum-many-body-leaderboard/open-problems/pull/221) and [#222](https://github.com/quantum-many-body-leaderboard/open-problems/pull/222) failed the repository's check on Dec 25,** because their metadata names a model that is not on its list. The fix is one word in each entry, by the owner of the entry.
- The [#67](https://github.com/quantum-many-body-leaderboard/open-problems/pull/67) and [#68](https://github.com/quantum-many-body-leaderboard/open-problems/pull/68) controls match the exact Ising energies. [On 2.6](audit/followup/README.md#exact-ising-energies-and-sampling-verdicts), #67 passed and #68 failed the second sampler's mixing checks with or without batching. #68 has since merged and was verified as exact. See [the latest comparison](audit/followup/qmbl_528.csv).
- What to do with the 18 superseded or finished branches that hold commits found nowhere else: [CLEANUP.md](CLEANUP.md).

## How this was made, and its limits

- Every branch was matched to its pull request by commit. Notes were read in full: 178 files on `heg-periodic-fields`, and those on the other branches, including a tracker from 2026-12-19 that only existed inside two entry branches.
- AI readers extracted the experiments. An automated check then looked up every decimal figure in its linked source. That check covered the first 428 rows. In 14 of them, one or two figures didn't match literally, mostly because they are rounded or come from a neighbouring file. **Open the source before you rely on a number.**
- The rows added since come from the logs in [log/](log/), and were written by an AI agent from the text of each log.
- Whether a pull request is open was read from the upstream repository's git references, not from its page.
- Raw data files and code were not re-run or checked.
- Upstream comments were read only in part. A maintainer's note on a pull request may be missing here.

## Machine-readable certified lower bounds

[Best verified lower-bound index](BEST_CERTIFIED_LOWER_BOUNDS.md) and [CSV](BEST_CERTIFIED_LOWER_BOUNDS.csv) select the strongest exact floor per instance from the [full historical registry](CERTIFIED_LOWER_BOUNDS.md). The index is a pinned reproducible snapshot; regenerate with [the generator](generate_best_lower_bounds.py) when the registry advances.
