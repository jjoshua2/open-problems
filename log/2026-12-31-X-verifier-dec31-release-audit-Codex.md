---
item: X-verifier-dec31-release-audit
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown
gain: none
date: 2026-12-31
index_commit: 952ea16b27883140f5c5552761a997dc6896789b
system: Verifier release and retrospective checks on frozen entries in the December 31 research index
method: Reproduce mixed-spin translation, Gaussian basis and kernel, MPS gauge, pairing, diagnostics and joint restart risks, then screen archived entries against affected routes
prior: X-verifier-dec31-integration, X-heg56-replay-integrity, X-verifier-review-dec31pm-muse and VERIFIER_AUDIT
baseline: research pin 986670bb285847f33a3fe917b9f64bea7a374723 and fork 21538b3b448bdaaf88dddfa016e598acd9b37823
control: Full Hubbard controls and targeted integration suites passed. Both independent checks reproduced the #229 deterministic energy within 8e-15 per site.
comparison: All 259 two-spin probes were below 1e-6. The largest residual was 4.64e-11. Earlier #344 windows differed by +0.011182 ± 0.003770 per site. No record status change.
retry: Collect fixed-seed pairs in the linked ledger. Preserve failures, missing inputs and warnings. Never reroll to obtain a pass.
outcome: mixed
evidence: audit
evaluator: jjoshua2/verifier research 2.11.0 at f45d8c2 and db29254, earlier MPS audit build eb8bc27 and subsequent controls as detailed in the ledger
artifacts: audit/verifier-dec31-release
branch: research-verify-dec31-controls
commit: f45d8c2faf121647efd80cc21e8c5f77ecd67b62
pr: https://github.com/jjoshua2/verifier/pull/58
---

# December 31 verifier release and record checks

[Claim](../claims/X-verifier-dec31-release-audit.md) · [Input ledger, PRs, failures and recheck instructions](../audit/verifier-dec31-release/README.md) · [Signed window comparisons](../audit/verifier-dec31-release/historical-audit.md)

The question was whether frozen entries pass the new checks. No fitting, solver change, submission or public ranking change. The eight CPU-hour planning budget covered local controls and diagnostic replays. The separately requested full pair campaign uses hosted runners with the ceilings in the ledger. Actual combined core-hours are unknown. All local numerical controls were on CPU. No end-to-end GPU speed claim.

## Integration and failures

- Merged #32, #33 and #34. Integrated the recovery and boundary work through #57 and #54. [#58](https://github.com/jjoshua2/verifier/pull/58) preserves the parents of #44 including #48, #46, #49, #51 and #55. Its merged tree matched the tested tree. [#59](https://github.com/jjoshua2/verifier/pull/59) incorporates late changes to #44 and #46. The deterministic kernel from #50 is present. Its separate workflow timed out after 11 successful groups. [#60](https://github.com/jjoshua2/verifier/pull/60) separates adapter jobs and remains contingent on [the complete matrix](https://github.com/jjoshua2/verifier/actions/runs/53058806619).
- Four synthetic chemistry fixtures failed in the first combined run after input identities changed. Rebuilt their provenance without relaxing the check. Candidate tests then passed 258 with one opt-in skip. The restart group passed 75. After correcting subnormal overflow, 19 focused late-head tests passed. Full Hubbard runs on the candidate and merged #59 had 131,072 draws per seed. Seven launcher tests passed. The [independent downstream controls](2026-12-31-X-verifier-58-launcher-Codex.md) add a killed-and-resumed gas pair and 36 modified receipts.
- Overlapping component suites included 230 gas, 166 combined MPS/chemistry, 59 lattice, 20 sampled chemistry and 19 large-basis tests across staged runs. Counts are not additive. High-memory suites were split. See `tests/test_joint.py`, `tests/test_chem_kernel_evidence.py`, the gas replay and compiled-kernel tests and `tests/test_pair.py::test_hubbard_pair` in the fork. These checks do not establish that every optional toolchain ran.
- The paired advisory fired on 5, 4 and 3 of 2,000 simulated stationary sequences at AR(1) coefficients 0, 0.5 and 0.95 respectively, and 456 of 500 shifted controls. This is an advisory. The #344 early window shows why the old independent warm-up checks remain necessary.
- The adverse MPS gauge control changed −9 to −9.0124479558 and is refused. Pathological H10 R1 cc-pVDZ and R1.4 cc-pVTZ basis frames are refused. At R1.8 cc-pVTZ the worst tested discrepancy fell from 4.47e−5 to 1.68e−6 Ha. The remaining error has no general bound. Check a stable active frame before interpreting microhartree differences.

- [#61](https://github.com/jjoshua2/verifier/pull/61) landed while the bundle was being checked. [#62](https://github.com/jjoshua2/verifier/pull/62) adds Gaussian import checks and prevents a pair with neither a distinct matching cut nor a sufficient independent sample from qualifying. 112 focused tests passed. On the integrated tree 125 passed with one opt-in pair skipped. The released tree at `bcf4ff03` matched the tested tree. Seven launcher tests passed on the exported bundle. The separate full Hubbard pair on the merged #62 revision also passed with 131,072 draws per seed.
- The first [#60 matrix](https://github.com/jjoshua2/verifier/actions/runs/53057455193) failed a pre-gas-recovery fixture with missing `n_sites`. The test now exercises a valid full HEG3D card with empty stop history and a rejected one-move restart. Seven local tests passed. CI head `bf345c03` includes #61 and #62. Julia remains optional.

## Component timings and checks

| CPU operation | Observed ratio | Check |
|---|---:|---|
| Ordinary 3D Ewald pair potential on FCC184 | 2.40× | Maximum 2.67e−15 Ha/cell change in the timed comparison. Bound applies to omitted real-space terms only. |
| Deterministic occupied-space QR projection | 10.3–17.0× | Fixed-integral near-dependent transformation differed by 1.28e−9 Ha. |
| Packed connected estimator | ≈29× on 22,018 connections | Compared 384 small spin sectors. |
| Repeated progress uncertainty | 3.78–6.68× | Preserved final rank, tail, blocking and chain checks. |

Recheck full elapsed time to a reliable error target, peak memory and effective draws per second separately. A faster single component does not imply a proportional speedup in paired verification.

## Decision

Use the published research bundle for new work only. See the [69-row plan](../audit/verifier-dec31-release/pairs.csv) and the [actual results](../audit/verifier-dec31-release/README.md#results-at-initial-publication). A targeted boundary pass alone says nothing about mixing. Accelerated pairs keep their classification. Do not alter prior labels, count an incomplete run, or infer official status from a research receipt.

## December 31 follow-up, 7:26 p.m. Eastern

The [attempt table](../audit/verifier-dec31-release/results.csv) and [checksums](../audit/verifier-dec31-release/cards.sha256) now include all original MPO batches and [the polarized gas control](https://github.com/jjoshua2/verifier/actions/runs/53058272054). Thirty MPS pairs passed with at most 4.95e−11 per-site absolute difference from the printed estimate. Sixteen omit optional variance. #16 changed by −0.04639 ± 0.33263 µHa/e from the official measurement, with log-amplitude R-hat warnings on both samplers. All 31 accepted entry objects were reproduced in full using the matching verifier implementation and the original instances. No official status changed.

[Batch 0](https://github.com/jjoshua2/verifier/actions/runs/53055132951/job/164286548746) had three successful pairs and one skipped sampling check. The estimated scratch requirement on #523 exceeded 8 GB. Its first contraction remains a screen. [The recovery claim](../claims/X-mpo-523-sampling-recovery.md) and [fixed-seed attempt](https://github.com/jjoshua2/verifier/actions/runs/53061658974) are separate from the original. The [#65](https://github.com/jjoshua2/verifier/pull/65) candidate passed 110 targeted tests with one opt-in skip. No threshold or shared pin was changed. [#60 CI](https://github.com/jjoshua2/verifier/actions/runs/53058806619) remains in progress. The [shorter test proposal](https://github.com/jjoshua2/verifier/pull/64) targets the CI branch.

## December 31 follow-up, 7:40 p.m. Eastern

[The previous #60 matrix](https://github.com/jjoshua2/verifier/actions/runs/53058806619) had seven successful groups and a [pseudopotential failure](https://github.com/jjoshua2/verifier/actions/runs/53058806619/job/164301522674) before the replacement head superseded it. Five atomic fixtures and two provisional-cylinder cases failed locally. The pairs lacked the instance and Hamiltonian identities required before comparison. The new fixtures use the full card builder, correct energy divisor and actual pair audit. A negative test copies the instance name across two different Be Hamiltonians and still gets no comparison. All eight checks passed. The wider overlapping suite passed 110 with one opt-in full Hubbard test skipped.

The [new #60 head](https://github.com/jjoshua2/verifier/commit/c119d90533256c59de427f422ea95ca401c61664) retains [#50](https://github.com/jjoshua2/verifier/pull/50) as an ancestor and has no runtime difference from bcf4ff03. The remote tree matched the locally reviewed tree. [All 15 groups and the aggregate](https://github.com/jjoshua2/verifier/actions/runs/53063238596) must pass before merge. The draft adapts [#64](https://github.com/jjoshua2/verifier/pull/64) at 3409b9df. The new partition covers all 47 physics cases once, including the 11.5 GB impurity case in a separate process after all parallel work. The H10 fixture still requires qualification and agreement with Hartree–Fock within four standard errors. An absent mandatory adapter now fails its CI job. Julia stays optional.

Short spin adapter checks using 256 warm-up sweeps gave 1.072393 ± 0.062836 total, against the exact sum 1.054510. All four local adapters (Flax, JAX, Python and C) failed R-hat and acceptance with one frozen chain. These are screens for adapter agreement. On the [previous JAX job](https://github.com/jjoshua2/verifier/actions/runs/53058806619/job/164301522884) the 4,096-sweep Flax and JAX scores qualified with warnings. The updated CI keeps this ordinary warm-up and requires qualification on that job. The short host comparisons must match the Flax failure gates, finish 16,384 draws and stay screens. No research threshold changed.

The [job manifest](../audit/verifier-dec31-release/workflow_jobs.csv) covers all 47 scheduled evidence jobs, including the bounded #523 recovery. All 69 frozen instances and Hamiltonians matched their hashes and the checkpoint references matched the inventory. Replaying the original per-card decisions reproduced the #523 skip and every accepted measurement, with 31 matching pair entries. The [attempt ledger](../audit/verifier-dec31-release/results.csv) now includes the killed #229 attempt as well as its retry. The [sampler diagnostics](../audit/verifier-dec31-release/samplers.csv) preserve the independent kinetic comparisons, tails, mixing and backend. Eleven ledger tests passed and 160 public JSON checksums matched. There were no open issues in the verifier fork at this check.

## December 31 follow-up, 7:46 p.m. Eastern

The [#64 proposal](https://github.com/jjoshua2/verifier/pull/64) closed without a separate merge. Its local Flax, JAX, C and Python checks finished successfully on both fixtures, including full sums, log amplitudes, Monte Carlo and CLI comparisons. The Hubbard adapter score qualified with warnings and was 3.125 standard errors below the exact sum, within the test's five-error cutoff. The short spin scores were unqualified as described above. Torch and Julia were unavailable locally. The [replacement #60 CI](https://github.com/jjoshua2/verifier/actions/runs/53063238596) remains pending behind the superseded run's aggregate.

**#65 memory correction.** An HDF5 file may contain a real prefix and a complex tensor at its right end. During right-to-left QR this can promote the canonical copy of earlier blocks to complex128. A regression using this file failed on a4af5b9. [552ed0c4](https://github.com/jjoshua2/verifier/commit/552ed0c4a6715a32a28464b5ebf930a32c71d580) counts the promoted blocks. Run `python audit/verifier-dec31-release/check_qr_storage.py PATH_TO_VERIFIER` with that checkout. On a 3×4 J1J2 cylinder at J2 = 0.5, varying the one complex site and six charge multiplicities, canonical storage exceeded the old second-copy allowance in 39 of 72 cases. The largest canonical-to-original byte ratio was 1.9535. All 72 fit the corrected allowance. Twelve all-real or all-complex controls kept their estimates. This compares tensor storage alone. The [frozen #523 card](../audit/verifier-dec31-release/jobs/53055132951/164286548746/523/first.json) gives float64. Its single recovery remains pinned to a1b6772e and cannot establish a result for a different source digest.

**Integration control.** The new #65 head passed 111 focused tests with one opt-in skip. The clean local combination of #60 c119d905 and #65 552ed0c4 matched the Git merge tree `8dfa3ec67f58c1fcb8471a38f9496b63aee02fea` computed from the two remote commits. All 126 selected tests passed in 145 s, including the opt-in full pair. The only two suite warnings were JAX deprecations. Run the control with `QMBL_FULL_PAIR=1 JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu python -m pytest tests/test_pair.py::test_hubbard_pair` on that tree. The 3×3 Hubbard fixture used seeds 1213 and 2213 with 131,072 draws each. Both samplers qualified with no gate warnings, 2.063 standard errors apart. Combined −0.8513532933 ± 0.0001216003 per site, compared to the analytic fixture −0.8514728205, a difference of +0.983 standard errors. This regression is outside the 69 frozen entries.

## December 31 follow-up, 8:13 p.m. Eastern

**35 of 69 research pairs passed.** The [frozen ledger](../audit/verifier-dec31-release/README.md) now has 31 lattice MPS pairs and four of the 15 record checks. Eleven gas record checks and 23 flagged historical checks remain. The two original technical failures stay visible. No official measurement, label, submission or live pin changed.

The [bounded #523 recovery](2026-12-31-X-mpo-523-sampling-recovery-Codex.md) finished with both 512-draw checks, 6.66e−16 gauge discrepancy, and −0.49554444346804805 per site. The job peaked at 7.907 decimal GB. The optional variance estimate was skipped. All 31 final MPS contractions now agree with their printed comparisons. Seventeen omit variance.

[Three mixed-spin gas pairs](../audit/verifier-dec31-release/README.md#first-mixed-spin-record-checks) at c891214b used ordinary 14-electron code, four workers and two kinetic methods. Both samplers in each pair reached 65,536 draws. No accelerated classification applied. Relative to the matched frozen official rows, #328 moved −6.951 µHa/e with unreliable uncertainty, #329 +5.104 ± 5.884 µHa/e and #330 −7.075 ± 3.968 µHa/e, with quadrature assuming independent reliable errors where quoted. #328 seed 20290328 had 8.29% single-draw variance concentration. The other seed gave a 3.098-standard-error kinetic-estimator warning. Neither score was restarted.

For #329 the first 256-point kinetic check had a 2.639 µHa/e peak and 0.1652 µHa/e RMS. Squaring the peak and dividing by the count times squared RMS puts 99.68% of squared disagreement in one point. Recorded and freshly recomputed reverse-mode values matched exactly. The 2h diagnostic increased the peak to 10.598 on the eight selected rows. This suggests step-size sensitivity. The original scoring gate accepted both the relative discrepancy (4.01e−6 versus 1e−3) and the mean discrepancy (1.46e−7 versus 1.17e−5 Ha total). Keep both kinetic advisories and the second-sampler tail warning. #330 had a first-sampler Hill estimate of 2.748 and a tail warning.

All four new combined entries matched full replays on their original source trees. All 180 JSON checksums and 14 ledger tests passed, including modified recovery limits, unreliable uncertainty and dropped advisory controls. The [#60 pseudopotential group](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164318248276) passed all 16 parts. The remaining matrix and aggregate must finish on c119d905 before merging. The reviewed #65 integration still has tree `8dfa3ec67f58c1fcb8471a38f9496b63aee02fea` with that head.

## December 31 follow-up, 8:31 p.m. Eastern

**Interrupted versus uninterrupted pairs.** Both optional restart regressions passed on the reviewed #60 and #65 combination, Git tree `8dfa3ec67f58c1fcb8471a38f9496b63aee02fea`. The fixture killed its own separate test process once per sampler, then continued it with the same command. The controls used temporary local fixtures. No live job or frozen run was interrupted. In each pair the resumed and uninterrupted summaries were identical. Only wall times differed inside the combined entries. The individual cards also record the stop locations and, for Hubbard, separate input paths.

| Fixture | Seeds | Draws per seed | Resumed after production block | Pair estimate ± SE | Warnings |
|---|---|---:|---|---|---|
| Helium, all electrons, neutral singlet | 5 and 6 | 1,048,576 | 3 and 6 after 4,000 moves | −2.227806459612909 ± 0.000934245940878666 Ha total | Hill indices 2.705 and 2.783 |
| Hubbard 3×3 periodic, one up and one down, U/t = 4 | 5 and 6 | 131,072 | 14 and 8 after 256 sweeps | −0.8516568352537612 ± 0.000121083429175593 per site | None |

Run `QMBL_FULL_PAIR=1 JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu python -m pytest tests/test_open_space_resume.py::test_a_killed_pair_is_the_unbroken_pair tests/test_resume.py::test_killed_pair_equals_unbroken_pair` with one BLAS and OpenMP thread. Python 3.12.16, pytest 9.2.0, 538.74 seconds. These two tests are opt-in skips in the [space](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164318248231) and [resume](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164318248361) jobs. The [scripts group](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164318248320) passed 17 parts in 1,426 s from first to last log timestamp. The impurity case ran alone at the end and reported 11.4 GiB peak. Host and Torch adapters passed their comparisons with Flax, retaining the unqualified short spin screens. Julia was unavailable. The full matrix is still pending.

**Passive spin evidence.** The [ledger check](../audit/verifier-dec31-release/spin_receipts.py) reconstructs the mean and real variance from equal-size blocks, accounting for Hamiltonian units and the difference between real variance and the complex squared residual. It cross-checks burn counts, measurement identity, and the original union of advisories. An absent report stays a gap. Three [tests with the frozen 50ee1029 observer](../audit/verifier-dec31-release/check_spin_receipts.py) passed on synthetic complex totals. They cover both sampler layouts, a stopped burn and eight corruptions including changed moments or warnings. This adds no results to the 69 frozen comparisons.

## December 31 follow-up, 8:50 p.m. Eastern

**[Third #60 matrix](https://github.com/jjoshua2/verifier/actions/runs/53063238596).** Fourteen of the 15 groups passed on c119d905. The [rest job](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164318248249) reported failures in four of its 51 files. The [aggregate](https://github.com/jjoshua2/verifier/actions/runs/53063238596/job/164336504951) correctly failed. All five assertions reproduced locally on the same source. The old fixtures provided incomplete evidence to the current verifier.

- Four spin tests changed the framework or replaced the planned file metadata after computing the state identity. The mock first cards failed audit before the second command could start. [The fix](https://github.com/jjoshua2/verifier/commit/58e5d84a654bfcf7ff3ba760d9c1d05e16e5dbcc) uses the production stamp with the final metadata. A separate negative control changes the framework from JAX to Flax after stamping and confirms the mismatch is still detected.
- The H10 fixture treated a second-cut label as a comparison result. The new case uses a 10-electron product state at R = 1.8 bohr with 12 active orbitals in the 140-function cc-pVTZ basis. It retains the directions with the largest overlap eigenvalues. The real evaluation includes integral checks, cuts after orbitals 6 and 4, and 32 independent sampling draws. Removing the cut gate fails. With a reported cut skip the 32-draw check suffices and a modified 31-draw card fails. Missing orbitals and a 129-orbital claim are still rejected.
- [Draft #67](https://github.com/jjoshua2/verifier/pull/67) independently repaired the same tests with synthetic cards. The five focused tests passed on 4486a365. Its merge with 58e5d84a conflicts in all four affected files. Keep the reviewed solution on #60 and leave #67 separate.

**[Replacement run](https://github.com/jjoshua2/verifier/actions/runs/53070719247).** All 26 tests passed locally in separate file processes, one H10, 13 batch, seven host and five hybrid. The remote head `58e5d84a654bfcf7ff3ba760d9c1d05e16e5dbcc` matched local tree `eb7316d574e49e78d384421dd7591a3dbc9a4ffc`. It retains #50 at 2501af12 and the research-stable base bcf4ff03 as ancestors. It changes only the four test files from c119d905. Prior group successes do not count towards the new 15 groups and aggregate.

**Integration with [#65](https://github.com/jjoshua2/verifier/pull/65).** The clean merge tree of 58e5d84a and 552ed0c4 is `805c080f41336fc71d63dabf26b880ed2f3bc17b`. It differs from 8dfa3ec6 only in the four fixtures. The local integration suite passed 136 tests in 555.91 seconds with one opt-in skip. The ten warnings comprised six JAX deprecations, three recommendations about the deliberately uneven chunk size and a multiplication warning in the infinite-projector rejection case. Run from the combined checkout with JAX x64 enabled on CPU and single-threaded BLAS and OpenMP.

```sh
python -m pytest -q -rs tests/test_hydrogen_audit.py tests/test_spin_batch.py tests/test_spin_host.py tests/test_spin_hybrid.py tests/test_mps_sampling_limits.py tests/test_chem_kernel_evidence.py tests/test_joint.py tests/test_pseudopotentials.py tests/test_last_lattices.py tests/test_pair.py
QMBL_FULL_PAIR=1 python -m pytest tests/test_pair.py::test_hubbard_pair
```

The second command ran the skipped control on that same tree and passed in 119.96 seconds. All **137 selected tests** passed across the two invocations. The Hubbard fixture again gave −0.851353293347719 ± 0.000121600302184 per site with no gate warnings. The two 131,072-draw scores were 2.063 combined errors apart. This regression does not replace a frozen score or transfer #523 to a different verifier. At 8:52 p.m. Eastern the new hosted jobs were queued. Both PRs remain drafts. The 47 hosted evidence job IDs still match the manifest, with 13 archived jobs and 34 outstanding. No changes to official status, active runs or verifier pins.

## December 31 follow-up, 10:51 p.m. Eastern

**[Verifier #60 merged](https://github.com/jjoshua2/verifier/commit/78bae66fee4a730aebb0ecddc3cbe58f1b2a04c9).** [Run 53070719247](https://github.com/jjoshua2/verifier/actions/runs/53070719247) passed all 15 groups and [the aggregate](https://github.com/jjoshua2/verifier/actions/runs/53070719247/job/164376015034). All 15 checkout logs identified b32fc33b, the test merge of 58e5d84a into bcf4ff03. The final merge has these exact parents in base, head order and tree eb7316d574e49e78d384421dd7591a3dbc9a4ffc. Git ancestry and [#50](https://github.com/jjoshua2/verifier/pull/50) both confirm incorporation of 2501af12. No product code changed on that merge.

**[#65](https://github.com/jjoshua2/verifier/pull/65) integration.** Its merge preview still referenced bcf4ff03 after #60 landed. To avoid merging a stale preview, 1da1eb8d2105245c1dc30cb53416d791626badb1 joins 552ed0c4 and 78bae66f without any change to tested tree 805c080f41336fc71d63dabf26b880ed2f3bc17b. All nine sampling-limit tests passed on this combination with two JAX deprecation warnings. [New CI](https://github.com/jjoshua2/verifier/actions/runs/53084547597) must pass before merging. [#67](https://github.com/jjoshua2/verifier/pull/67) changed from the earlier fixture proposal to b0d80de5, a separate BLAS reproducibility test, and was left alone.

**42 of 69 research pairs accepted.** The [seven additional ordinary gas pairs](../audit/verifier-dec31-release/README.md#seven-more-mixed-spin-record-checks) reproduced exactly through the c891214b score decisions and full entry arithmetic. All 14 scores retained 65,536 draws. Among six comparisons with usable nominal errors, #331 had the largest absolute shift at 1.937 combined SE. #454 seed 20300454 had a single draw responsible for 7.59% of variance and a warned kinetic-estimator difference. No significance claim. Preserve the kinetic warning for #332, both mixing warnings on #49 and #50, and all tail warnings.

[Flagged #17](https://github.com/jjoshua2/verifier/actions/runs/53057245032/job/164293382636) stopped at 9,574.89 s during the first sampler's local-energy work. At 50ee1029 the ordinary evaluator used four workers with chunk 64. The compiled pair2d kernel did not support this parameter layout. The original decision replay confirmed the time gate, no usable estimate, no second score and no completed closing diagnostics. Keep its 49,152 completed draws separate from 3,840 partial energy rows. See [runtime investigation](../claims/X-verifier-17-runtime.md). All 47 job identities matched. No live pins, submissions or official statuses changed.

## December 31 follow-up, 11:03 p.m. Eastern

**#17 timing and recovery.** [Separate timing windows](2026-12-31-X-verifier-17-runtime-Codex.md) on the frozen inputs project about 2.4 and 3.9–4.4 hours per sampler at chunk 8, before overhead. The earlier chunk-64 local timing process exited 137. The first hosted attempt has a documented time gate and no estimate. On a separate audit branch, all 37 controls passed, including a full Hubbard pair across a public-file handoff. [One fixed-seed attempt](https://github.com/jjoshua2/verifier/actions/runs/53085787124) is queued on 43132af7. Each sampler has a separate time budget. Preserve all original gates, the rejected initial attempt, the strict runtime match and the first card. A planned pause alone is never a completed pair. No live runs or official rows changed.

**Mixed gas #495.** [Job 164291090836](https://github.com/jjoshua2/verifier/actions/runs/53056540980/job/164291090836) reached the time gate in the first local-energy block on c891214b. No estimate or second score. See [runtime investigation](../claims/X-verifier-495-runtime.md). The archived original and its full list of downstream missing evidence are preserved. The 42 accepted pairs remain unchanged. Four unsuccessful attempts now include two with successful later recoveries. There are 25 original pairs without an archived attempt.

**11:10 p.m. Eastern.** The [#495 runtime check](2026-12-31-X-verifier-495-runtime-Codex.md) found the exact frozen layout eligible for capped3d. Synthetic controls agreed with isolated JAX and projected about 3.51 hours including the two 256-row derivative comparisons, before overhead. The [one replacement workflow](https://github.com/jjoshua2/verifier/actions/runs/53086560365) checks for AVX-512 before spending a sampler budget. No new result yet. Compiled measurements remain accelerated only. The [#17 first stage](https://github.com/jjoshua2/verifier/actions/runs/53085787124/job/164385700315) is running. The [#65 integration tests](https://github.com/jjoshua2/verifier/actions/runs/53084547597) are underway.
