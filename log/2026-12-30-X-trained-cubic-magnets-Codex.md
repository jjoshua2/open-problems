---
item: X-trained-cubic-magnets
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: 38.760 allocated vCPU-hours for the four sampler processes, including timeouts. Fit and checks separate
gain: 0.10565% below the queued quadratic estimate #632 on 64. None established on 96
date: 2026-12-30
index_commit: 5d662a9636e9585e0d1f9e78c566305b2af9be44
system: Heisenberg/pyrochlore-2x2x4_64_P and Heisenberg/shuriken_96_P
method: Normalized cubic Lanczos with and without diagonal columns versus three-step Lanczos on trained projected pair magnets
prior: X-krylov-normalized-cubics, X-retained-direction-large, X-spin-burn-verified, E-413, E-496, F-242
baseline: Signed K2 and retained bond response on each frozen projected pair from 645d369c94a317e85774b6e973e240697d4b416e
control: passed reconstruction of both hosts and 6 isolated verifier logpsi checks, maximum dense relative amplitude difference 7.63e-8
comparison: 64 combined minus #632 = -0.00052599 +/- 0.00003213 per site, full research pair. Both 96 first samplers stopped at the time limit. Only matched screens support the 96 improvement
retry: Do not reopen a verdict. A new 96 study needs measured capacity for both full protocols and a new claim. For symmetry, test a spin-raising penalty on independent witnesses and held-out chains
outcome: mixed
evidence: research only
evaluator: FP64 C++ and NumPy at 0c96cb97ea00d16012a5877f91448dedca1a033f plus full edge audit 1e2247b9947a0209b11c88aec824569b20f7ff43. Research verifier 2.10.0 at 248067cfa4da20afa2d92c50c1670c1254aa2b9b for the full research pairs
artifacts: https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets/evidence
branch: research/trained-cubic-magnets
commit: f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/659
---

## Full measurements and submissions

Pyrochlore 64 combined passed and is queued in [#659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659). Shuriken 96 remains inconclusive. Neither first sampler finished its budget, so neither state was submitted. The overall failure of [run 52650192265](https://github.com/jjoshua2/open-problems/actions/runs/52650192265) reflects those two timeouts. The [code, exact checkpoints, CPU breakdown, per-chain totals and checks](https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets) are frozen. The [pair workflow](https://github.com/jjoshua2/open-problems/blob/9f37dcd5a5a8dfbdcf2bc97f9dd37f34dc83cd80/.github/workflows/trained-cubic-magnets.yml) is pinned independently of later documentation.

### Pyrochlore 64 combined

[Artifact and offline replay](https://github.com/jjoshua2/open-problems/tree/565bd3bb744d52321b2e4040135c1a1143860f69/research/trained-cubic-magnets/evidence) · [New entry](https://github.com/jjoshua2/open-problems/tree/41b9e836c224235140273c8bb8a7d9adf31b5a8f/submissions/Heisenberg/pyrochlore-2x2x4_64_P) · [Validation passed](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52665730423) · [Organizer queue](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659#issuecomment-8207802321)

| Sampler and seed | S·S per site ± SE | Draws | Burn / total wall s | Warnings |
|---|---:|---:|---:|---|
| Hybrid PT 7764201 | −0.498367093 ± 0.000033211 | 65,536 | 3,579 / 4,674 | Tails, minimum Hill 2.152 |
| Exchange 7764202 | −0.498377842 ± 0.000036390 | 65,536 | 508 / 1,333 | Tails, Hill 2.533. Log-amplitude R-hat 1.0211 and possible modes (7/1,024 chains) |

**−0.498371977 ± 0.000024531**, 0.218 combined SE apart. Exit zero and passed. Both energy R-hats ≤1.0076. Bulk and tail ESS each above 59,000. The three error estimates differed by factors of 1.020 and 1.110. Both thermalisation tests passed. No capped burn, skipped check, nonfinite field, frozen chain or unreliable SE. All 64 half-chain square-root Hill fits exceeded two. The largest draws contributed 2.88% and 2.64% of variance, the largest chains 3.15% and 2.70%. Both reports show spikes. No stability alerts. Omitting any single production block kept each mean below −0.49834. No omission enters the estimate. The amplitude mode warning leaves some mixing uncertainty.

Signed differences in millionths per site were −5,972 ± 201 vs the public target, −526 ± 32 vs #632 and −544 ± 33 vs its [full guided check](2026-12-28-X-spin-burn-verified-Codex.md). Each individual sampler still beats #632 by over three combined errors if both SEs are quadrupled as a sensitivity check. The difference from the [retained response](2026-12-29-X-retained-direction-large-Codex.md) is −248 ± 33 nominal, with unreliable first-sampler SE on that earlier result. These independent comparisons use quadrature. The matched screen below is separate. QMBL has yet to measure the new state.

The two raw Pauli totals were −127.58197572 ± 0.00850197 and −127.58472743 ± 0.00931586. Divide by 256 to obtain S·S per site. Reconstructing both means from the original blocks and recombining the two original cards reproduced the entry. PT evaluated 7,886,934 of 12,713,984 requested local-energy rows after identical input reuse. Compact exchange skipped 4,890,936 padded connections and passed its dense control. All 16 and 4 block checks passed, maximum absolute difference 5.69×10⁻¹⁴ or smaller. Repeat checks were exact. Guided burn replayed 2,973 paths on the first score and one on the second. Both maximum final errors were below 10⁻⁸.

The [independent sensitivity bound](https://github.com/jjoshua2/open-problems/blob/8b3281f47eef9d57b4794f0b2262993696e3ece1/research/diagnostics/pyrochlore64-7-chain-deletion-bound/README.md) limits the shift from hypothetically removing any seven equal-length exchange chains to 0.000096563/site. This leaves at least 0.00043528 below the #632 point. The bound addresses the observed sample only. All chains remain in the result.

### Shuriken 96 time limits

Both jobs used 256 ladders × 16 replicas with random starts. The first score in each pair exited 3. Both pair commands exited 1 with `passed=false`, `failed_stage=first` and `second_skipped=true`. There is no entry.json or seed-agreement statistic for either. The step named “Complete the second sampler and assess the pair” propagated the failure. Its name does not indicate that a second sampler ran.

| Arm and first seed | Actual burn | Draws / requested | Wall s | Evidence and decision |
|---|---:|---:|---:|---|
| [Basic 7796101](https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets/evidence/96-1) | 4,096 guided + 16 ordinary | 16,384 / 65,536 | 14,440.9 | `time_cap`, unqualified screen. 7796102 skipped |
| [Combined 7796201](https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets/evidence/96-2) | 3,524 / 4,112, guide only | 0 / 65,536 | 14,436.3 | `time_cap_in_burn_in`, no estimate. 7796202 skipped |

Basic spent 13,570.7 s in burn, including 2,223.6 s in the final 16 ordinary sweeps. Four blocks give a raw Pauli total of −169.02525035 ± 0.01454350, or **−0.440169923 ± 0.000037874/site, screen only**. The blocks reproduce the card mean. R-hat reached 1.0030, the error ratio was 1.09 and the four local-energy checks passed. The tails warned. Square-root Hill was 2.389, the 0.1% fit was undefined (`/values/alpha_0p1pct` nonfinite) and 5 of 32 half-chain fits fell below two. There were spikes, with 2.41% maximum draw and 3.68% maximum chain variance share. No formal stability alert fired. None of this supplies the missing 49,152 draws or independent sampler.

Combined spent the full cap in guided burn. The report ended at 3,524 sweeps with the `burn_over_cap` advisory. The card failed both the time and hybrid checks. The summary records missing work counts, incomplete burn and production evidence, count and gate errors and null energy and uncertainty. There are no production blocks, local-energy checks or tail fits. Neither timeout tests whether the state itself lost. A future separately reserved study should first time a late guided block, the ordinary transition and both production protocols on the intended hardware. Do not restart these pairs or reduce the budget.

The final live QMBL feed on 2026-12-30 had no organizer measurement on either cell. The shuriken public bar was −0.4382598958 ± 0.0000125 and the strongest pending estimate was [#633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) at −0.440094464 ± 0.000011285. Its [full quadratic recheck](2026-12-28-X-spin-burn-verified-Codex.md) was −0.440077629 ± 0.000011510. The [retained response](2026-12-29-X-retained-direction-large-Codex.md) also lacks a qualified pair. The existing shuriken row stands. No second submission on either cell.

### Reproduction and scope

On resuming the review, a dedicated checkout at a35c7491f38f6489d1c1189c51362a6ab894ebf7 passed start.sh and verify.py --pins. At a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c the magnet protocol was unchanged. Ubuntu 22.04 supplied four vCPUs per job. Pyrochlore used an EPYC 9V45, shuriken basic an EPYC 9V74 and shuriken combined a Xeon Platinum 8370C. The four scoring processes totaled 34,884 wall seconds before multiplying by allocated cores. Jobs overlapped. Hardware and state both changed between the two shuriken jobs, so their timings cannot isolate the cost of adding columns. FP64 C, NetKet 3.23.0, Python 3.13.18 and JAX 0.8.3. The binary checkpoint rebuilt byte for byte for all three arms. The offline and regular builds agreed locally. The isolated [upstream v1.14.4](https://github.com/quantum-many-body-leaderboard/verifier/tree/d3af78f6beb71468b3fe7e0d35bf298802f002fc) amplitude checks passed for all three on 48 fixed rows per arm. This tests loading and signed amplitudes only. The organizer's runtime and energies are unknown.

[Complete evidence and audit.py](https://github.com/jjoshua2/open-problems/tree/f8d25caaff5e8cbe66f30faba0d9fbc6bb5cbeb7/research/trained-cubic-magnets/evidence) include all three plans, all four original scorecards, available logs, passive reports and verdicts. Checked all three ZIP hashes and all 23 FILE digests, then compared all 11 reassembled CARD files byte for byte with the artifacts. All checkpoint, guide and reference file digests matched the frozen reconstruction. Offline replay matched both failure stages as well as the successful combination. No spin trace was requested. Only block aggregates and card diagnostics are available for post-run review. No private sampler progress was published. The research pin was still unchanged at cf27ba785a4cbfc34185149e584d32d2048672d9.

## Matched test

The 64-site pyrochlore and 96-site shuriken Heisenberg magnets are periodic with 192 unit bonds each. Same host, sector (Sz zero), calibration, bridge, regularization and CPU budget on each arm. All results are S·S per site. Lower is better. K2 means the signed two-step polynomial. Prior means the retained response on the same host. These paired differences are measured on shared draws. Public variational rows and pending submissions are separate targets.

| Sites and correction | Screen energy ± nominal SE | Δ K2 ×10⁶ | Δ prior ×10⁶ | Eligibility |
|---|---:|---:|---:|---|
| 64 basic | −0.4982471 ± 0.0000604 | −383 ± 18 | −78 ± 28 | prior shift below 3 SE |
| 64 combined | −0.4984221 ± 0.0000729 | −557 ± 38 | −255 ± 45 | independent test, borderline tail |
| 64 three-step | −0.4991348 ± 0.0002757 | −1284 ± 262 | −982 ± 256 | unstable tails |
| 96 basic | −0.4402158 ± 0.0000327 | −55 ± 6 | −32 ± 10 | independent test |
| 96 combined | −0.4402381 ± 0.0000366 | −76 ± 13 | −54 ± 15 | independent test |
| 96 three-step | −0.4404972 ± 0.0001036 | −344 ± 88 | −312 ± 88 | unstable tails |

The diagonal extension lowered energy by 174 ± 27 millionths on 64 and 22 ± 13 on 96 versus basic. K3 led combined by 727 ± 259 and 268 ± 85 in paired differences. Its Hill exponents were 1.35–1.57 and one draw contributed 19–51% of the squared influence in each test. Avoid ranking by nominal SE. Complete-exchange sums on the first 192 held-out rows per seed put K3 lowest in energy and residual variance on all four replays. The 96 combined replay lost to K2 on one small subset. Those subsets reuse the original chains.

Both cubic fits violate singlet cancellation on every one of 48 fixed witnesses per cell. Polynomial controls cancel to 7.6e−11 or better. Report Sz zero only. The test diagnoses symmetry breaking without estimating its total weight. The [scorer](https://github.com/jjoshua2/verifier/blob/248067cfa4da20afa2d92c50c1670c1254aa2b9b/qrec_verify/hamiltonians.py) fixes Sz.

## Attempts in order

GitHub-only review at the pre-claim commit. No local startup receipt. Runners used public Ubuntu x86-64 and four OpenMP threads with single-threaded BLAS. Parent SHA-256 digests for 64 and 96 are `5a5984a582c656d5c9a8dc30c45fbf6483cc84a85dbf0c6496f66595319ceddc` and `d2e159b33e9873a62d353b71461e9c1b6f3df5d5a31dc433cb92890ea14d3007`. [Candidate SHA-256 list](https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets/SHA256SUMS).

| Run | Conditions and status |
|---|---|
| [Local tests](https://github.com/jjoshua2/open-problems/actions/runs/52647628786), [pilot](https://github.com/jjoshua2/open-problems/actions/runs/52648053035) | Small controls, 11,456 archived signed rows, node checks, per-action costs. |
| [Fit and screen](https://github.com/jjoshua2/open-problems/actions/runs/52648389027) | 24 chains, 160 determinant + 96 bridge sweeps, thin 2, 5% direct. Pilot 711064/711096, fit 816400/819600, tests 816401–2/819601–2. 64 CPU s per arm per stage in blocks of 96. All six used 192.2–193.3 CPU s each including postprocessing, plus shared sampling. On 64, held-out rows per arm per seed numbered 10,368–11,232. On 96 the range was 5,952–7,968. |
| [Audit](https://github.com/jjoshua2/open-problems/actions/runs/52648941580) | Independent chain jackknife reconstruction, full neighborhood replay, original weights frozen. |
| [Isolation failure](https://github.com/jjoshua2/open-problems/actions/runs/52649571129) | Dense checks passed. The runner denied namespaces before any verifier sampling. |
| [Ubuntu 22.04](https://github.com/jjoshua2/open-problems/actions/runs/52649772575), [fast host](https://github.com/jjoshua2/open-problems/actions/runs/52649876370) | Isolation retained. All six reference checks passed. Fast algebra compared with original on 15,552 rows, maximum relative difference 5.2e−9. |
| [64 combined](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933309486) | 7764201 / 7764202, both qualified with warnings. Submitted as #659. |
| [96 basic](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933308977) | 7796101 timed out after 16,384 draws. 7796102 skipped. |
| [96 combined](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933309497) | 7796201 timed out during burn. 7796202 skipped. |
| [Offline build](https://github.com/jjoshua2/open-problems/actions/runs/52650427604), [round trip](https://github.com/jjoshua2/open-problems/actions/runs/52650627686), [raising test](https://github.com/jjoshua2/open-problems/actions/runs/52650855330) | Binary equivalence, all three checkpoint hashes, signed residuals for S+ on fixed witnesses. |

Full protocol per pair uses 256 × 16 tempered chains with hybrid production and 1024 independent second-sampler chains. Requested 4096 guided sweeps plus 16 ordinary, 65,536 samples per sampler, host chunk 8192, chunk 4096, diagnostics and compact second energy. Four hours per sampler within a 340-minute pair deadline. Keep any stop, warning and failed gate.

At the initial check the published variational targets were [−0.4924(2)](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Heisenberg/pyrochlore-2x2x4_64_P.json) and [−0.4382598958(125)](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Heisenberg/shuriken_96_P.json). Existing entries [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) and [#633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) remain frozen. No rerolls. All submitted estimates use the full pair only.
