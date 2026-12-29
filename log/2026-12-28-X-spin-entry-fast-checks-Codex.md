---
item: X-spin-entry-fast-checks
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: unknown
gain: none claimed, 40 to 60 percent fewer model rows in the second local energy
date: 2026-12-28
system: Heisenberg pyrochlore 64, shuriken 96, 216 and 384 and J1-J2 square 196
outcome: mixed
evidence: own sampling, own verifier runs with short warm-up, separate corrected screens
branch: spin-lanczos-entry-checks-20261228
commit: 78abecff2a82888b6a6a8206a0c4f1efcc5e0399
pr: https://github.com/jjoshua2/open-problems/pull/47
---

# Signed Lanczos entries and faster independent spin checks

[Research PR #47](https://github.com/jjoshua2/open-problems/pull/47) · [Entry branches, hashes, logs and queue receipts](https://github.com/jjoshua2/open-problems/tree/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission) · [Transfer experiment](2026-12-28-X-spin-quadratic-verification-Codex.md) · [Verifier PR #3](https://github.com/jjoshua2/verifier/pull/3)

## Four validated submissions in the QMBL queue

Each state has its own new branch from QMBL main `b9c04d4335e76e6b17a231e27eea86e344210531`. No weights or previous entries changed. All four submissions passed the format validator independently and together. The isolated v1.14.3 JAX log-amplitude checks covered 932 configurations with no sign errors. The energies are in S·S units per site. None has an official measurement.

| Candidate | Energy ± SE | Evidence and comparison |
|---|---:|---|
| [Pyrochlore 64](https://github.com/jjoshua2/open-problems/blob/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission/64.md) | −0.49784599 ± 0.00002075 | 131,072 draws on the equivalent C state. Below #183 by 0.00131852, nominally 31.21 SE. Tail and R-hat warnings. |
| [Shuriken 96](https://github.com/jjoshua2/open-problems/blob/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission/96.md) | −0.44009446 ± 0.00001129 | 131,072 draws on the equivalent C state. Below #246 by 0.00011261, nominally 5.70 SE. Tail, R-hat, thermalization and possible mode warnings. |
| [Square 196 at J₂ = 0.6](https://github.com/jjoshua2/open-problems/blob/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission/196.md) | −0.47703278 ± 0.00001233 | 131,072 native draws using the stabilized signed polynomial. No full pair. |
| [Shuriken 384](https://github.com/jjoshua2/open-problems/blob/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission/384.md) | −0.43919394 ± 0.00002587 | 8,192 native draws with residual penalty. Below the listed variational target. Only 1.34 SE from the stronger historical team estimate. |

The [local pairs](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full) on 64 and 96 passed the unchanged scorer with short warm-up due to the NetKet override problem. Independent 4,096-sweep checks with 16 chains were within 1.15 combined SE. Keep them separate. Full corrected pairs are still needed. Earlier entries #183 and #246 have the same warm-up caveat.

**Submission status.** All four upstream PRs are open. Each head SHA matched the branch in the manifest. All four passed the upstream validate workflow and received queue acknowledgments. QMBL will run two new measurements per state. Leave every submitted head frozen because a push restarts its queue position.

| State | Upstream PR, validation and queue confirmation |
|---|---|
| Heisenberg/pyrochlore-2x2x4_64_P | [#632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) · [validated](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52435471423) · [queued](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632#issuecomment-8172089842) |
| Heisenberg/shuriken_96_P | [#633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) · [validated](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52435522958) · [queued](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633#issuecomment-8172097953) |
| J1J2/square_196_P_0.6 | [#634](https://github.com/quantum-many-body-leaderboard/open-problems/pull/634) · [validated](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52435529829) · [queued](https://github.com/quantum-many-body-leaderboard/open-problems/pull/634#issuecomment-8172098595) |
| Heisenberg/shuriken_384_P | [#635](https://github.com/quantum-many-body-leaderboard/open-problems/pull/635) · [validated](https://github.com/quantum-many-body-leaderboard/open-problems/actions/runs/52435544979) · [queued](https://github.com/quantum-many-body-leaderboard/open-problems/pull/635#issuecomment-8172100017) |

## Why shuriken 216 stays out

Two fresh [preassigned seeds](https://github.com/jjoshua2/open-problems/blob/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission/PLAN.md) tested the same 0.95/0.95 coefficients and 5% full-ratio proposals. We used 16 chains per seed split evenly between stored and random starts. After the 200 preparation sweeps and 512 dressed sweeps, we retained all 32,768 draws. Seed 719191 gave −0.43945646 ± 0.00010652 and 719203 gave −0.43949105 ± 0.00004966. The pooled −0.43947376 ± 0.00005865 is 0.29 nominal SE worse than #343. The per-seed square-root Hill estimates were 1.55 and 1.75. The group means were within 1.4 SE, so start agreement alone missed the tail risk. Increasing warm-up did not fix it. Keep #343. [Raw chains and independent energy checks](https://github.com/jjoshua2/open-problems/tree/78abecff2a82888b6a6a8206a0c4f1efcc5e0399/research/x-j1j2-sq196-frust/transfer/submission)

## Verifier preview

For expensive spin states try [2.7.0rc2](https://github.com/jjoshua2/verifier/tree/f20bff4c7ba79c3f990c36d95b7ae9c87e23d296/experiments/compact_spin) on a fresh research pair. Use its own `run_pair.py --spin-compact --spin-diagnostics` with the normal inputs. The index runtime stays at 2.6.2. The preview keeps every sample. In the second estimator it skips only zero matrix elements paired with an exact copy of the input. Each production block cross-checks energy and the Hermitian control on random positions against the dense expression. The first estimator, both samplers and all burn and production budgets stay unchanged. Early stopping and custom starts remain screen-only.

Across two CPU timing passes on five frozen inputs including each seed's energy extremes, the compact calculation processed 40–60% fewer model rows and ran 1.55–2.78× faster. All tested local energies and control values matched the dense results exactly. The largest absolute per-site difference from the native code was below 3.045 × 10⁻¹². These are local-energy timings. A full run still has to pay for burn, proposals, dense checks and compilation. The square-16 CLI parity run kept all warnings and matched the energies, SEs, gates, repeat checks, counts and diagnostics. See PR #3 for the two overlapping test suites and skipped checks.

### Full control pair and C host comparison

The [complete replay and host screens](https://github.com/jjoshua2/verifier/tree/f20bff4c7ba79c3f990c36d95b7ae9c87e23d296/experiments/compact_spin#full-budget-pair-and-matched-c-host-screens) ran on verifier `4f196182516a0a5ae00fb03dc3b0c3c6aefbf568`. The full TFIsing 10 pair at seeds 134 and 135 used 4,096 sweeps and 65,536 samples per side. Both energies, SEs, advisories and the entire combined summary matched the archived fixture. TFIsing 10 had no padding to remove.

With the frozen C implementations, compare identical seeds, 16 chains, 64 actual burn sweeps and 1,024 samples per mode. The order was reversed for the second cell. The counts include sampling and dense checks.

| Cell | Seed | Dense → compact host rows | Dense → compact score time | First block Hill √n |
|---|---:|---:|---:|---:|
| Pyrochlore 64 | 3012064 | 404,952 → 298,456 | 14.91 → 12.14 s | 1.46 |
| Shuriken 96 | 3012096 | 470,488 → 363,992 | 32.21 → 27.42 s | 1.81 |

Both paths gave identical statistics, gates, block histories and final chain diagnostics, including spike and tail warnings. The internal score times exclude process startup and reflect a single short run per mode on a shared CPU. These technical screens do not enter an energy estimate, establish asymptotic tail behavior or predict the speed of a full pair.
