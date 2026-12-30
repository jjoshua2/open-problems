---
item: X-trained-cubic-magnets
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: unknown
gain: unknown
date: 2026-12-30
index_commit: 5d662a9636e9585e0d1f9e78c566305b2af9be44
system: Heisenberg/pyrochlore-2x2x4_64_P and Heisenberg/shuriken_96_P
method: Normalized cubic Lanczos with and without diagonal columns versus three-step Lanczos on trained projected pair magnets
prior: X-krylov-normalized-cubics, X-retained-direction-large, X-spin-burn-verified, E-413, E-496, F-242
baseline: Signed K2 and retained bond response on each frozen projected pair from 645d369c94a317e85774b6e973e240697d4b416e
control: passed reconstruction of both hosts and 6 isolated verifier logpsi checks, maximum dense relative amplitude difference 7.63e-8
comparison: Combined minus previous on fresh chains was -255 +/- 45 and -54 +/- 15 millionths per site on 64 and 96. K3 led both screens with unreliable tails.
retry: Complete the original shuriken pairs, preserving any failures. Test a total-spin penalty on new held-out witnesses before reusing the cubic recipe.
outcome: mixed
evidence: research only
evaluator: FP64 C++ and NumPy at 0c96cb97ea00d16012a5877f91448dedca1a033f plus full edge audit 1e2247b9947a0209b11c88aec824569b20f7ff43. Research verifier 2.10.0 at 248067cfa4da20afa2d92c50c1670c1254aa2b9b for the full research pairs
artifacts: https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets
branch: research/trained-cubic-magnets
commit: 19632552ac8525d1119488a77349d01ffbe431ef
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/659
---

## Full measurements and submissions

Pyrochlore 64 combined passed and is queued in [#659](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659). Both shuriken pairs are still running in [run 52650192265](https://github.com/jjoshua2/open-problems/actions/runs/52650192265). The [code, exact checkpoints, CPU breakdown, per-chain totals and checks](https://github.com/jjoshua2/open-problems/tree/19632552ac8525d1119488a77349d01ffbe431ef/research/trained-cubic-magnets) are frozen. The [pair workflow](https://github.com/jjoshua2/open-problems/blob/9f37dcd5a5a8dfbdcf2bc97f9dd37f34dc83cd80/.github/workflows/trained-cubic-magnets.yml) is pinned independently of later documentation.

### Pyrochlore 64 combined

[Artifact and offline replay](https://github.com/jjoshua2/open-problems/tree/565bd3bb744d52321b2e4040135c1a1143860f69/research/trained-cubic-magnets/evidence) · [New entry](https://github.com/jjoshua2/open-problems/tree/41b9e836c224235140273c8bb8a7d9adf31b5a8f/submissions/Heisenberg/pyrochlore-2x2x4_64_P) · [Validation passed](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52665730423) · [Organizer queue](https://github.com/quantum-many-body-leaderboard/open-problems/pull/659#issuecomment-8207802321)

| Sampler and seed | S·S per site ± SE | Draws | Burn / total wall s | Warnings |
|---|---:|---:|---:|---|
| Hybrid PT 7764201 | −0.498367093 ± 0.000033211 | 65,536 | 3,579 / 4,674 | Tails, minimum Hill 2.152 |
| Exchange 7764202 | −0.498377842 ± 0.000036390 | 65,536 | 508 / 1,333 | Tails, Hill 2.533. Log-amplitude R-hat 1.0211 and possible modes (7/1,024 chains) |

**−0.498371977 ± 0.000024531**, 0.218 combined SE apart. Exit zero and passed. Both energy R-hats ≤1.0076. Bulk and tail ESS each above 59,000. The three error estimates differed by factors of 1.020 and 1.110. Both thermalisation tests passed. No capped burn, skipped check, nonfinite field, frozen chain or unreliable SE. All 64 half-chain square-root Hill fits exceeded two. The largest draws contributed 2.88% and 2.64% of variance, the largest chains 3.15% and 2.70%. Both reports show spikes. No stability alerts. Omitting any single production block kept each mean below −0.49834. No omission enters the estimate. The amplitude mode warning leaves some mixing uncertainty.

Signed differences in millionths per site were −5,972 ± 201 vs the public target, −526 ± 32 vs #632 and −544 ± 33 vs its [full guided check](2026-12-28-X-spin-burn-verified-Codex.md). Each individual sampler still beats #632 by over three combined errors if both SEs are quadrupled as a sensitivity check. The difference from the [retained response](2026-12-29-X-retained-direction-large-Codex.md) is −248 ± 33 nominal, with unreliable first-sampler SE on that earlier result. These independent comparisons use quadrature. The matched screen below is separate. QMBL has yet to measure the new state.

### Reproduction and scope

On resuming the review, a dedicated checkout at a35c7491f38f6489d1c1189c51362a6ab894ebf7 passed start.sh and verify.py --pins. At a46dae7fca6ad3dbacde7d0c3fed48ac0d99470c the magnet protocol was unchanged. Ubuntu 22.04 hosted the original measurements on four EPYC 9V45 vCPUs per job. FP64 C, NetKet 3.23.0, Python 3.13.18 and JAX 0.8.3. The binary checkpoint rebuilt byte for byte for all three arms. The offline and regular builds agreed locally. The isolated [upstream v1.14.4](https://github.com/quantum-many-body-leaderboard/verifier/tree/d3af78f6beb71468b3fe7e0d35bf298802f002fc) amplitude checks passed for all three on 48 fixed rows per arm. This tests loading and signed amplitudes only. The organizer's runtime and energies are unknown.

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
| [96 basic](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933308977) | 7796101 / 7796102, first sampler active |
| [96 combined](https://github.com/jjoshua2/open-problems/actions/runs/52650192265/job/162933309497) | 7796201 / 7796202, first sampler active |
| [Offline build](https://github.com/jjoshua2/open-problems/actions/runs/52650427604), [round trip](https://github.com/jjoshua2/open-problems/actions/runs/52650627686), [raising test](https://github.com/jjoshua2/open-problems/actions/runs/52650855330) | Binary equivalence, all three checkpoint hashes, signed residuals for S+ on fixed witnesses. |

Full protocol per pair uses 256 × 16 tempered chains with hybrid production and 1024 independent second-sampler chains. Requested 4096 guided sweeps plus 16 ordinary, 65,536 samples per sampler, host chunk 8192, chunk 4096, diagnostics and compact second energy. Four hours per sampler within a 340-minute pair deadline. Keep any stop, warning and failed gate.

At the initial check the published variational targets were [−0.4924(2)](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Heisenberg/pyrochlore-2x2x4_64_P.json) and [−0.4382598958(125)](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/main/data/Heisenberg/shuriken_96_P.json). Existing entries [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) and [#633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) remain frozen. No rerolls. All submitted estimates use the full pair only.
