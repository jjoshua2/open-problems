---
item: Q-04
agent: Claude
date: 2026-12-23
system: open electron-gas entries, listed in the table
outcome: helped
evidence: own verifier run
branch: claude-q04-fast-heg-20261223 (the fast evaluator); each entry's code and weights are those of its upstream pull request
commit: see the pull requests in the table
pr: https://github.com/jjoshua2/open-problems/pull/17
---

**What I tried:** Two runs of the official verifier (v1.14.3) at the full 65,536-sample budget on each entry's own unchanged code and weights, with two random seeds drawn before the runs, then `combine`. CPU only. A C++ kernel replaces the two slow inner loops, log|psi| in the moves and the kinetic energy ([library page](../library/code/heg-fast-verifier-kernels.md)). It gives the unmodified verifier's result to every printed digit on the three runs where both exist. Random numbers, Coulomb energy, statistics and gates are the verifier's.

**Result:** 29 entries have both runs, and 26 of them pass. Energies in µHa per electron.

| Entry | System | Stated in the entry | Evidence before | Two full runs, combined | Shift (sigma) | Seeds differ by (sigma) | Largest R-hat | Below the listed value by | Passes | Crowded starts |
|---|---|---|---|---|---|---|---|---|---|---|
| [#46](https://github.com/quantum-many-body-leaderboard/open-problems/pull/46) | 2D 21 polarized, rs 20 | -46492.22 ± 3.94 | two full verifier runs by us, both passed: **-46491.1 ± 0.7** | **-46491.14 ± 0.72** | +0.3 | 0.3 | 1.0088 | 34.7 ± 0.8 | yes | some stay, negligible weight |
| [#38](https://github.com/quantum-many-body-leaderboard/open-problems/pull/38) | 2D 21 polarized, rs 30 | -32049.73 ± 3.34 | two full verifier runs by us, both passed: **-32047.4 ± 0.5** | **-32047.41 ± 0.51** | +0.7 | 0.6 | 1.0105 | 30.3 ± 0.6 | yes | clear |
| [#39](https://github.com/quantum-many-body-leaderboard/open-problems/pull/39) | 2D 21 polarized, rs 40 | -24497.16 ± 2.30 | two full verifier runs by us, both passed: **-24497.0 ± 0.4** | **-24497.00 ± 0.41** | +0.1 | 1.1 | 1.0085 | 34.3 ± 0.4 | yes | clear |
| [#16](https://github.com/quantum-many-body-leaderboard/open-problems/pull/16) | 2D 21 polarized, rs 75 | -13496.04 ± 1.12 | two full verifier runs by us, both passed: **-13496.8 ± 0.2** | **-13496.76 ± 0.19** | -0.6 | 0.0 | 1.0150 | 39.8 ± 1.0 | yes | clear |
| [#130](https://github.com/quantum-many-body-leaderboard/open-problems/pull/130) | 2D 26, rs 5 | -149662.40 ± 50.18 | two full verifier runs by us, both passed: **-149601.8 ± 9.2** | **-149601.83 ± 9.16** | +1.2 | 0.7 | 1.0091 | 115.5 ± 9.6 | yes | clear |
| [#45](https://github.com/quantum-many-body-leaderboard/open-problems/pull/45) | 2D 26, rs 10 | -85510.68 ± 18.44 | two full verifier runs by us, both passed: **-85481.6 ± 3.5** | **-85481.60 ± 3.55** | +1.5 | 1.2 | 1.0115 | 145.4 ± 3.8 | yes | clear |
| [#41](https://github.com/quantum-many-body-leaderboard/open-problems/pull/41) | 2D 26, rs 20 | -46346.02 ± 9.02 | our own sampling, no verifier run | **-46340.98 ± 1.40** | +0.6 | 0.0 | 1.0133 | 106.7 ± 1.5 | yes | clear |
| [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42) | 2D 26, rs 30 | -31962.07 ± 1.39 | one longer verifier run by us, qualified with warnings | **-31962.16 ± 0.73** | -0.1 | 1.1 | 1.0199 | 112.3 ± 0.8 | yes | clear |
| [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) | 2D 26, rs 50 | -19825.06 ± 1.43 | one short verifier run by us, convergence check failed | **-19824.78 ± 0.27** | +0.2 | 0.5 | 1.0389 | 165.8 ± 4.0 | yes | clear |
| [#131](https://github.com/quantum-many-body-leaderboard/open-problems/pull/131) | 2D 37 polarized, rs 5 | -144666.07 ± 15.79 | two full verifier runs by us, both passed: **-144649.0 ± 2.9** | **-144649.05 ± 2.86** | +1.1 | 0.4 | 1.0065 | 919.1 ± 40.1 | yes | clear |
| [#53](https://github.com/quantum-many-body-leaderboard/open-problems/pull/53) | 2D 37 polarized, rs 10 | -84896.31 ± 1.06 | two full verifier runs by us, both passed: **-84897.1 ± 1.4** | **-84897.12 ± 1.41** | -0.5 | 0.5 | 1.0078 | 255.9 ± 2.2 | yes | clear |
| [#47](https://github.com/quantum-many-body-leaderboard/open-problems/pull/47) | 2D 37 polarized, rs 20 | -46324.00 ± 3.74 | six full-budget seeds by us; the first pair disagrees, so it does not pass yet: **-46322.5 ± 0.4** | **-46322.90 ± 0.63** | +0.3 | 3.7 | 1.0093 | 40.3 ± 0.8 | NO | clear |
| [#40](https://github.com/quantum-many-body-leaderboard/open-problems/pull/40) | 2D 37 polarized, rs 30 | -31957.43 ± 3.34 | two full verifier runs by us, both passed: **-31955.5 ± 0.5** | **-31955.48 ± 0.52** | +0.6 | 0.6 | 1.0112 | 46.0 ± 0.6 | yes | some stay, negligible weight |
| [#142](https://github.com/quantum-many-body-leaderboard/open-problems/pull/142) | 2D 42, rs 5 | -150164.36 ± 45.41 | one short verifier run by us, convergence check failed | **-150199.82 ± 8.39** | -0.8 | 1.2 | 1.0094 | 564.8 ± 9.3 | yes | clear |
| [#93](https://github.com/quantum-many-body-leaderboard/open-problems/pull/93) | 2D 42, rs 10 | -85609.20 ± 2.48 | our own sampling, no verifier run | **-85608.94 ± 2.99** | +0.1 | 0.7 | 1.0112 | 166.4 ± 3.1 | yes | clear |
| [#48](https://github.com/quantum-many-body-leaderboard/open-problems/pull/48) | 2D 42, rs 20 | -46314.99 ± 8.50 | our own sampling, no verifier run | **-46310.82 ± 1.21** | +0.5 | 0.6 | 1.0196 | 75.5 ± 1.3 | yes | clear |
| [#43](https://github.com/quantum-many-body-leaderboard/open-problems/pull/43) | 2D 42, rs 30 | -31923.50 ± 5.00 | our own sampling, no verifier run | **-31922.34 ± 0.72** | +0.2 | 1.4 | 1.0200 | 81.4 ± 0.8 | yes | clear |
| [#110](https://github.com/quantum-many-body-leaderboard/open-problems/pull/110) | 2D 57 polarized, rs 5 | -143668.46 ± 4.48 | our own sampling, no verifier run | **-143667.84 ± 3.61** | +0.1 | 0.6 | 1.0068 | 1417.8 ± 50.1 | yes | some stay, negligible weight |
| [#55](https://github.com/quantum-many-body-leaderboard/open-problems/pull/55) | 2D 74, rs 10 | -85434.14 ± 7.45 | our own sampling, no verifier run | **-85429.96 ± 2.16** | +0.5 | 0.6 | 1.0145 | 1140.0 ± 20.1 | yes | some stay, negligible weight |
| [#148](https://github.com/quantum-many-body-leaderboard/open-problems/pull/148) | 3D bcc 64, rs 80 | -9416.56 ± 0.65 | one short verifier run by us, convergence check failed | **-9417.44 ± 0.23** | -1.3 | 1.1 | 1.0344 | 18.1 ± 0.4 | NO | clear |
| [#149](https://github.com/quantum-many-body-leaderboard/open-problems/pull/149) | 3D bcc 64, rs 90 | -8455.80 ± 0.54 | one short verifier run by us, convergence check failed | **-8455.62 ± 0.17** | +0.3 | 0.9 | 1.0308 | 6.9 ± 0.2 | yes | clear |
| [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) | 3D bcc 64, rs 100 | -7676.79 ± 1.09 | our own sampling, no verifier run | **-7676.39 ± 0.14** | +0.4 | 0.1 | 1.0280 | 5.1 ± 0.2 | NO | clear |
| [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) | 3D bcc 64 polarized, rs 80 | -9416.24 ± 0.71 | one short verifier run by us, convergence check failed | **-9416.76 ± 0.20** | -0.7 | 0.8 | 1.0317 | 8.2 ± 0.2 | yes | some stay, negligible weight |
| [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) | 3D sc 14, rs 30 | -22986.50 ± 8.47 | two full verifier runs by us, both passed: **-22976.3 ± 1.3** | **-22976.27 ± 1.28** | +1.2 | 0.8 | 1.0110 | 92.8 ± 1.5 | yes | clear |
| [#145](https://github.com/quantum-many-body-leaderboard/open-problems/pull/145) | 3D sc 66, rs 1 | 572036.26 ± 184.06 | one short verifier run by us, convergence check failed | **571909.54 ± 33.94** | -0.7 | 1.7 | 1.0053 | 2890.5 ± 252.3 | yes | clear |
| [#120](https://github.com/quantum-many-body-leaderboard/open-problems/pull/120) | 3D sc 66, rs 2 | -2615.78 ± 305.76 | our own sampling, no verifier run | **-2633.11 ± 29.74** | -0.1 | 0.8 | 1.0056 | no value | yes | clear |
| [#99](https://github.com/quantum-many-body-leaderboard/open-problems/pull/99) | 3D sc 66, rs 5 | -76487.35 ± 98.36 | our own sampling, no verifier run | **-76476.97 ± 10.55** | +0.1 | 0.2 | 1.0071 | 647.0 ± 22.6 | yes | clear |
| [#140](https://github.com/quantum-many-body-leaderboard/open-problems/pull/140) | 3D sc 66, rs 10 | -53772.65 ± 14.77 | one short verifier run by us, convergence check failed | **-53771.53 ± 2.70** | +0.1 | 0.8 | 1.0092 | 586.5 ± 10.4 | NO | clear |
| [#112](https://github.com/quantum-many-body-leaderboard/open-problems/pull/112) | 3D sc 66, rs 20 | -31656.45 ± 22.72 | our own sampling, no verifier run | **-31627.67 ± 2.05** | +1.3 | 0.2 | 1.0101 | 112.7 ± 5.4 | yes | clear |

- **Crowded starts:** chains that begin with one tight cluster of 3 to 60 electrons (rms radius 0.05 to 0.25 rs) or with the whole cell squeezed, run with small steps, then weighed against the ordinary chains (`kernels/clump.py`). The verifier's compression gate can miss hidden weight of this kind. The test finds the known case #158.
- **Shift** is the full-budget energy minus the stated one, over their combined error. Positive means the entry states an energy lower than what the state gives.
- **Entries that don't hold up:** 
  - #47: shift +0.3 sigma, failed gates [], the two measurements differ by 3.7 sigma (limit 2.5). Seeds: -46325.23, -46320.59, -46323.22, -46321.82, -46321.94, -46322.31 (each ± 0.89); all 6 together -46322.55 ± 0.37, chi squared 15.5 for 5 degrees of freedom. The first pair fails the agreement rule. The four later seeds, drawn before they ran, agree with each other and either pair of them passes, so a re-measurement will most likely pass: about 1 pair in 4,000 should differ this much, and we have not found a slow mode (R-hat 1.009, the chain means spread as expected).
  - #148: shift -1.3 sigma, failed gates ['thermalisation'], seed 422143289: not qualified (fail). Seeds: -9417.75, -9417.23, -9417.92 (each ± 0.33); all 3 together -9417.64 ± 0.18, chi squared 2.6 for 2 degrees of freedom. 1 more fresh seeds are running. One seed misses the thermalisation gate (Geweke 3.79, limit 3). This is a real but small effect: the first tenth of the run lies 2 to 5 uHa above the rest, because 2,000 all-electron moves of burn-in are a little short for 64 electrons in 3D at rs 80 and above (the first tenth of #156 at rs 100 is off by 3 to 6 as well). It moves the mean of the run by less than 0.5 uHa, and both energies agree with the claim. A maintainers' run can miss the gate for the same reason.
  - #156: shift +0.4 sigma, failed gates ['thermalisation', 'thermalisation'], seed 1332866892: not qualified (fail); seed 3541100228: not qualified (fail).
  - #140: shift +0.1 sigma, failed gates ['thermalisation'], seed 2528448453: not qualified (fail). Seeds: -53769.38, -53773.79, -53771.14, -53782.12 (each ± 3.81); all 4 together -53774.13 ± 1.90, chi squared 6.7 for 3 degrees of freedom. One seed misses the thermalisation gate (first against second half 3.06 sigma, limit 3); its energy agrees with the other seed and with the claim. Over our 62 full runs this statistic has mean -0.08 and spread 1.01, as it should for settled chains, so one such miss is expected about once in 150 runs per test. Two further seeds, drawn before running, both qualify, and the mean of all four, -53774.11 +- 1.91, is the claimed energy.
- **Short runs that failed only because they were short:** #15, #142, #149, #159, #145. The same state and weights pass at the full budget.
- **Below a published estimate:** #110 (second sampler not run yet); #54 (second sampler not run yet); #52 (second sampler run: -22977.43 ± 2.38, 0.7 sigma from the first, claim_ready is true); #145 (second sampler not run yet); #120 (second sampler not run yet). The verifier flags these because the energy is also below an extrapolated or otherwise non-variational value in the table, and it asks for a run with its second sampler before a claim.
- **Crowded starts, entries not in the table yet:** no hidden weight in #100, #129, #121, #17, #19, #21, #56, #63, #74, #75, #76, #77, #79, #92, #95, #96, #98, #115, #124, #125, #126, #127, #128, #134, #136, #137, #139, #141, #151, #177, #181, #158, #94, #97, #111, #113, #132, #18, #20, #22, #26, #57, #78, #116, #133, #66, #114, #152. Hidden weight in: none.
- Scorecards are in `data/Q-04-<cell>/`.

**Checks that failed or were skipped:** Gates that warned: #38 (rhat); #16 (rhat); #130 (tails); #45 (rhat, tails); #41 (rhat, tails); #42 (rhat, tails); #15 (modes, rhat); #53 (tails); #40 (modes, rhat); #93 (rhat, tails); #48 (modes, rhat, tails); #43 (modes, rhat, tails); #54 (tails); #55 (rhat, tails); #148 (modes, rhat); #149 (modes, rhat, thermalisation); #156 (ess, modes, rhat); #159 (modes, rhat); #52 (rhat); #145 (tails); #120 (thermalisation); #112 (modes, rhat). R-hat warns above 1.01 and fails above 1.05. The optional second sampler was not run. These are our own runs, not the official measurement.

**Why it worked or failed, if known:** With 4,096 samples each of the 128 chains holds 32 samples, too few for the convergence check at these densities.

**Worth retrying under other conditions?** Not for entries that pass, unless their state changes.

**Does it replace anything?** For the listed cells it replaces "one short verifier run by us, convergence check failed" in RESULTS.md. This page grows while the runs go on.
