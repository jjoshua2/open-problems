---
item: X-heg-window21
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-29T05:30Z
branch: codex/heg-window21
index_commit: e28588317f3f1f7376c3d757ea7cd17dcf879a8d
system: HEG2D/square_21_P_21_0_30
method: Polarized three-round liquid, angular transfer and nonlinear density stars with signed two-sided controls
prior: N-09, X-heg-range-direct, V-135, F-163, X-refit-21p30-rounds-verifier-muse
baseline: 21/5 liquid at feb32fbdaeeee386b8d81034cb35e77aefdba446 carried to 30, then equal-step refit. Compare separately to unchanged PR 38 at 04ac32204.
change: Transfer angular windows, then measure four full shells with the same plane waves and matched training
gate: Positive saving in µHa/e exceeding three chain and largest block errors with independent confirmation and satisfactory diagnostics
budget: Four pinned low-priority CPU threads, 10 GB total, no GPU. Screen 60 steps on 2048 walkers per refit, retain stable candidates only. Stop by 2026-12-30T02:03Z or earlier for failed gates.
---

**Plan**

Transfer the two radial environments and measured gradient metric from X-heg-range-direct to HEG2D/square_21_P_21_0_30, a follow-up to N-09, X-iterated-backflow-polarized (released) and X-refit-21p30-rounds-verifier-muse. Check the polarized rounds parent independently. Measure frozen and refitted angular contributions on top, controlling capacity and range, and try a small portable evaluator. Use the live research verifier and check memory before any full measurement. No changes to existing entries.

**Criteria**

Keep #38, the strongest credible same-cell study including V-135 and the matched parent distinct. Require kinetic and sampling checks, independent trajectories and more than three paired chain and block errors for a trial improvement. A leaderboard claim would also need like-for-like full measurements, source and checkpoint identity and a new submission branch. Document non-improvements and verifier failures too.

**Earlier attempts**

F-163's reduced refit and the 49-term extension did not improve #38. The earlier rounds retry did not train and an upstream pair on #38 ran out of memory. Here the short fields and data split are new. Use pinned CPU and a memory ceiling.

**2026-12-29 14:31 UTC.** The claim predates start.sh. The index_commit above is the verified parent of claim cdfdf93d3, not a retroactive startup receipt. Read the new policy on a separate checkout, start.sh at 55d6acbe56 and [frozen briefing](https://github.com/jjoshua2/open-problems/blob/9216bc0e93ee7da7cfcac6349ef3b89fa84c3ba2/AGENTS.md) at 9216bc0e93ee7da7cfcac6349ef3b89fa84c3ba2. Research pin 9d3ac1701450cee06016a8e7cb9c863ca7537dc0 unchanged. No other active test on this exact instance and method. X-verifier-heg21 covers other PRs, X-polarized-113-iterated covers 113. No changes to their work.

The [parent and PR 38](https://github.com/jjoshua2/open-problems/blob/2111c2bcad7f65ecf14234a5bd456894d5068190/research/heg-periodic-fields/window21/replay.md) passed separate full research pairs. Angular transfer as-is loses, refitting helps. Unrestricted short-range terms produce extreme tails. Finish the constrained screen and confirm the stable selection with independent chains and fresh full measurements. Do not pool the failed 4096 screen. Freeze the entry only after checking source, checkpoint and live competition.

**2026-12-29 19:33 UTC.** [Star research pair](https://github.com/jjoshua2/open-problems/tree/28edde6e3b61b57904979e1b23bb906fbecb6524/research/heg-periodic-fields/window21/data/pairstar) qualified at −32062.568 ± .132 µHa/e, tail and second R-hat warnings, both uncertainties usable. [The shorter radial variant](https://github.com/jjoshua2/open-problems/blob/28edde6e3b61b57904979e1b23bb906fbecb6524/research/heg-periodic-fields/window21/density.md) has unreliable uncertainties. Do not promote. All research pairs finished at 9d3ac1701450cee06016a8e7cb9c863ca7537dc0. New launcher 2.7.2 via start.sh at 998336d6c36823d5fca850a39671bd90a0f77fbc between jobs. Star is in a fresh upstream rehearsal on unchanged 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be, seeds 9122941 and 9122942. Review both cards and crowded configurations before a new submission. The concurrent float audit on archived rounds states has no overlap with this double-only refit and fresh pair.

**2026-12-29 22:32 UTC.** The star checkpoint passed both local upstream runs. The previous update mislabelled the rehearsal launcher's version as 2.7.2. Its actual research pin 0cc96966e85493fce7f28d19c43e365bd15eec0d is 2.9.1. The upstream evaluator is unchanged at 83528b6f. Applied the new precision guidance, with a crowded diagnostic pending. Preserve star as the independent entry candidate.

Within this same 21/30 claim, diagnose the short-range tail problem by interpolating the expanded star parameters toward regular at 1/4, 1/2 and 3/4. At 1/4 also move only the scalar coefficients or only the determinant and displacement coefficients. Check endpoint parity. Hold training fixed. Screen on one fresh ordinary 64 × 1024 sample per trial with a common star control, matching Hermitian error reduction and the pinned tail statistic. Keep negative results. Require alpha above 2, no sign or kinetic implementation concerns in the bulk, and a positive saving greater than .03 µHa/e and three chain and block errors to escalate a step. Confirm a selected step on independent paths. One further research pair at most, subject to time. Hard stop unchanged. No additional cell or change to any measured entry.

**2026-12-29 22:46 UTC.** [#657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657) opened on 79f46cfbc85c92e5dd0c4161c8c3debfad4f61c7, validation passed, frozen. [Local upstream and build evidence](https://github.com/jjoshua2/open-problems/blob/5e777591eda767e44aebe035e6c7104fbaf8d907/research/heg-periodic-fields/window21/verification.md). The 3/4 step failed the tail diagnostic. The full and motion-only 1/4 steps failed the shifted derivative threshold on the worst pilot point, so restrict those two to tail stress. Fresh launch 25ec3f4a4371799cbdbb5e20d7d2129e9e243842, research c33ce403b20e71c6776f03eab727efa4cd9f1f0a, upstream 83528b6f. Read latest BCC replay instructions. Use both starts and give unadjusted differences before signed checks.

One final short-range training experiment under the same 21P/30 item. On the existing 64 compressed examples per update add a local-energy penalty using the tangent of the pair-relative kinetic term, h=.004 in scaled coordinates. Estimate the full residual against the current training median. Take .25 µHa/e at 250 µHa/e RMS, bounded near singularities. Test the partial Jacobian by independent differences and retain a zero-strength control. Refit the original and extended radial spaces equally, same schedule as restrained and regular with the .3 amplitude penalty and .5 guide. Use two 60-step fits and compare on fresh chains to the original refit, restrained or star. Keep the raw and signed contrasts, start and time errors, and near-pair tails. As before require Hill above 2, >.03 µHa/e and >3 chain and maximum block errors plus adequate controls to advance. Prefer a fresh independent two-start confirmation over a further full pair if time is short. No further entry under this claim. Same CPU/RAM and 02:03 UTC stop.

**2026-12-29 23:29 UTC.** Both 60-step pair-curvature refits completed. The coarse refit missed the shifted .0001 threshold by a factor of 2.92 and stays excluded. The fine refit (starFine, 193d1f0d387e5b1ba73b937079a018dc884f03dfda02180802d457b30d2b4125) passed the pilot and missed the separate .01 artificial stress tolerance. Against #657 on the screen it gave raw bridge +.451 ± .118 and signed +.298 ± .028 µHa/e at Hill 3.095. The separate-chain difference alone is unresolved. Keep the earlier restrained original-range control, clearly distinguished from an equal-curvature refit.

Before a further full research pair, check actual extreme direct draws against signed AD. Use the largest 32 energy deviations, 16 largest squared gradients and 16 closest pairs of both screen banks. Require maximum kinetic discrepancy below .0001 µHa/e. Confirm with untouched star and starFine replicas 4 and 5, 64 chains per law, burn 2048 and 2048 retained. Require the predeclared gain and both start types consistent, and alpha above 2 on both 65,536 panels of starFine replica 4. Use new research seeds 9122951 and 9122952, same workers and chunk if time allows. Keep #657 frozen. Also use the archived longControl samples to characterize the four measured shells and disjoint second and sixth angular harmonics with the exact finite square exchange baseline. This is a single-cell description only.

Closed as mixed. See the [experiment log](../log/2026-12-29-X-heg-window21-Codex.md) and [entry #657](https://github.com/quantum-many-body-leaderboard/open-problems/pull/657).
