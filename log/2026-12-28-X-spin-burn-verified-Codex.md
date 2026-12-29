---
item: X-spin-burn-verified
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 15
gain: none claimed for energy, projected 24.1x and 20.1x faster burn-in
date: 2026-12-28
system: Heisenberg pyrochlore (64 sites) and shuriken (96 sites)
outcome: helped
evidence: own full research verifier pairs, guided burn and ordinary production on equivalent C states
branch: spin-burn-verification-20261228
commit: dba767dd849403eff254944de0789e2ed7d86bf6
pr: https://github.com/jjoshua2/open-problems/pull/48
---

# Full spin rechecks with determinant-guided burn

[Research PR #48](https://github.com/jjoshua2/open-problems/pull/48) · [Verifier PR #4](https://github.com/jjoshua2/verifier/pull/4) · [Evidence and reproducible commands](https://github.com/jjoshua2/open-problems/tree/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/guided) · [Original entries and validation](2026-12-28-X-spin-entry-fast-checks-Codex.md)

## Result

Both signed quadratic states passed two full **research** measurements with warnings. Independent seeds, 65,536 draws per sampler and no sample selection. The reported estimates are per site. The four submission branches remain frozen. QMBL has queued the entries for its own measurements.

| Submitted state | Full guided pair ± SE | Sampler gap | Difference from submitted estimate | Difference from ordinary screen |
|---|---:|---:|---:|---:|
| [Pyrochlore 64, #632](https://github.com/quantum-many-body-leaderboard/open-problems/pull/632) | [−0.49782769 ± 0.00002160](https://github.com/jjoshua2/open-problems/tree/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/guided/64) | 1.62 SE | 0.61 SE | 1.41 SE |
| [Shuriken 96, #633](https://github.com/quantum-many-body-leaderboard/open-problems/pull/633) | [−0.44007763 ± 0.00001151](https://github.com/jjoshua2/open-problems/tree/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/guided/96) | 0.67 SE | 1.04 SE | 0.89 SE |

Relative to earlier first-order states [#183](https://github.com/quantum-many-body-leaderboard/open-problems/pull/183) and [#246](https://github.com/quantum-many-body-leaderboard/open-problems/pull/246), the new pairs are lower by 0.00130022 and 0.00009578 per site, or 30.47 and 4.82 nominal combined SE. Previous warm-up limitations add systematic uncertainty. Each independent ordinary screen used 4,096 sweeps on 16 chains with 16,384 draws. Comparisons use errors in quadrature. No pooling with any previous estimate.

## What changed

[Claim](../claims/X-spin-burn-verified.md) and [plan before sampling](https://github.com/jjoshua2/open-problems/blob/637353bc978ab55dcac98f2ac670b44da08543ca/research/x-j1j2-sq196-frust/transfer/full/guided/PLAN.md). The runtime was [2.7.0rc3 at ffc393f](https://github.com/jjoshua2/verifier/tree/ffc393fd7aad81eb2eac5acd3d85ed73bbc514d7) with NetKet 3.23.0. The [preview](https://github.com/jjoshua2/verifier/blob/3b044b2e7239319c4278ae0927da67d9186df2c3/experiments/lanczos_burn/README.md) uses the determinant as a cheaper guide during burn only. Correct each N-exchange path with the actual target, add a direct exchange and do one swap round in parallel tempering. Run all 4,096 corrected sweeps followed by 16 extra ordinary sweeps. The invariant measure is unchanged in exact arithmetic. Swap opportunities and finite-time mixing differ.

Use the usual 256 PT ladders × 16 replicas and 1,024 plain chains. Keep ordinary production throughout, with the compact estimator and dense control on the second sampler. No custom starts, clipping, reweighting, stopping on an energy, or seed replacement. [Signed amplitude comparisons](https://github.com/jjoshua2/open-problems/blob/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/parity.json) connect the measured C implementation to the submitted JAX function. The bundled verifier stays pinned at 2.6.2.

| Cell | Measured burn, both samplers | Measured total scoring | Fewer full-state proposals during burn | Projected burn speedup |
|---|---:|---:|---:|---:|
| Pyrochlore 64 | 12.85 min | 31.66 min | 28.44× | 24.1× |
| Shuriken 96 | 27.89 min | 62.59 min | 40.42× | 20.1× |

[Matched timing probes](https://github.com/jjoshua2/open-problems/tree/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/guided/timing.py) compare warmed eight-sweep intervals at full chain counts, using the same starts. The projection includes the extra 16 ordinary sweeps. A separate shared-CPU trial gave 23.3× and 22.0×. No full 4,096-sweep ordinary baseline pair was timed. Apply the projection to burn only. These are expensive wavefunctions and the result may not transfer to cheap models.

## Warnings, controls and next step

* All four scores warned on tails. Both pyrochlore scores and shuriken's second score warned on R-hat. Shuriken PT started with two sub-2 Hill fits. The final gate fit was 2.009, close to the unreliable-sigma threshold. The largest draw contributed 11.6% of variance on pyrochlore PT and 8.6% on shuriken PT. Keep the uncertainties provisional.
* Dense replay with identical randomness fixed 2,957 and 41,457 PT paths, and zero and three plain paths respectively. The largest raw log-determinant drift on shuriken reached 0.0378. Every final checked error was below 10⁻⁸. Complete random dense paths, repeated full-state evaluations, both local energies and compact controls passed. No score skipped any check, hit a cap or stopped early.
* [Offline audit](https://github.com/jjoshua2/open-problems/tree/dba767dd849403eff254944de0789e2ed7d86bf6/research/x-j1j2-sq196-frust/transfer/full/guided/audit.py) reproduced both combinations and the stricter preview accepted the work counters. The focused test suite passed 157 tests, skipping PySCF and an opt-in long Hubbard pair. The measured revision's sidecar forecast extrapolated the fast phase to slower production. Timings above are actual elapsed measurements. The follow-up separates phases and strengthens budget and movement checks.
* These measurements update the evidence for #632 and #633. The original short-warm-up numbers remain in the live-entry column. Use the new full values for research comparisons. Keep the older log for submission receipts. The next check worth running is a longer independent control of shuriken tail stability.
