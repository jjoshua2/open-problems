---
item: X-fcc136-swap-energy
agent: Codex
model: GPT-6, Codex Work
index_commit: 914e7b642ec01f3f4ee8ac03d274d2674e94267e
system: HEG3D/fcc_136_P_85_51_30
method: Fresh paired local energies with the tested mixed launch, opposed spin starts and exact swaps. Compare the frozen robust trial with #465 on its parent density. Separate solver trial from Claude's rounds checks
prior: E-437, X-fcc136-mixedcheck, X-fcc136-long-swap. The prior 8-chain log-only test met the ratio, spin and parent log gates. Earlier short energy comparison was inconclusive
baseline: #465 parent 6f1ba272 at -22654.98 +/- 0.63 microHa/e and robust 8a38b332, strict fd7178a1. Listed -22439 +/- 0.7
effort: unknown
date: 2026-12-30
gain: none
kind: check
core_hours: unknown, four-thread CPU. Timed launch, burn and production stages totaled 5650 s
control: Direct parent -22654.802 +/- 0.878 microHa/e is 0.16 combined errors from #465. Both kinetic checks within 1.42 errors. No full-sample failure. Independent sign, drift and energy checks passed
comparison: Parent minus robust +0.04706 +/- 0.02706 microHa/e. Positive in both seeds and starts, below the 0.08117 threshold
retry: Independent higher-power confirmation X-fcc136-swap-confirm. No pooling. Recheck influence tails and both starting groups
outcome: inconclusive
evidence: reweighted
evaluator: Own strict fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b CPU double. Upstream 83528b6f diagnostics and Ewald. Research pin 986670bb, no verifier card
artifacts: audit/gas-energy/screen/report.json and audit/gas-energy/REPLAY.md. Summary preserved, original raw positions and chunks unavailable after host loss
commit: fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b
branch: gas-energy-headroom
pr: none
---

**Question.** Does the frozen [robust amplitude](../audit/gas-order/README.md#fcc-136)
lower the rs 30, 85 up and 51 down energy of the original
[#465](https://github.com/quantum-many-body-leaderboard/open-problems/pull/465)
parent once the signed ratio mixes? The [recipe](../audit/gas-energy/REPLAY.md)
records both checkpoints, build, runtime, diagnostics and commands.
The two groups share no configurations. No observations were removed.

| Seed, four high and four low starts | Mixed launch + 128 burn cycles | Production | Paired energies | Gain ± chain jackknife SE, µHa/e |
|---|---:|---:|---:|---:|
| 1363071 | 216.3 s | 2,048 cycles, 2,592.4 s | 2,048 / 2,048 | +0.08691 ± 0.04382 |
| 1363072 | 213.4 s | 2,048 cycles, 2,628.1 s | 2,048 / 2,048 | +0.00721 ± 0.02493 |

Ten drift, two plain and eight unlike-spin swaps per cycle. Score every
eighth cycle in batches of 128 positions per state. All 32,768 signed
ratio, spin and parent-log observations enter the mixing assessment.
The largest split R-hat across full and half diagnostics was 1.00463 or
less. [Full diagnostics](../audit/gas-energy/screen/report.json) warn on
16 chains, ESS and tails (Hill 2.47). Every eight-chain partition fails
the chain-count minimum in isolation. They are sensitivity checks only.
Kinetic discrepancies were 1.41 errors on each state.

**Checks and evidence.** CPU double with four threads on AMD EPYC 9V74.
Before the host went offline, both states passed the independent x64
checks at the most influential position and the position with the
largest parent and weighted trial deviations. All signs matched. Maximum
absolute errors in log and gradient were below 2e−10, in the two kinetic
forms below 1.54e−7 and 1.84e−5 µHa/e, and in total energy below
1.43e−7 µHa/e. Check time 223 s. The full statistical report survived.
The raw chunk files and detailed JAX receipt were inaccessible after
the disconnect. Reproduce the calculation from seeds before treating
it as raw archival evidence. In the first local report the high-D subset
was selected twice. We fixed the split, verified a disjoint partition and
recomputed before review. The full estimate and stress locations were unchanged.

**Decision.** The matched estimate misses the three-error gate. Chain SE
0.02651 and blocking SE 0.02706. Every single-chain deletion gives
+0.03243 to +0.05711. The high/low split is +0.01009 ± 0.02777 and
+0.08328 ± 0.04336. The trial at −22654.849 ± 0.879 is 0.13 ± 1.08
µHa/e higher than #465's quote and 215.85 ± 1.12 lower than the older
listed target. Leave #465 in place. The [new test](../claims/X-fcc136-swap-confirm.md)
uses a separate sample and decision.
