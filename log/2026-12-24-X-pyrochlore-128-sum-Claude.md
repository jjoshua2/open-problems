---
item: X-pyrochlore-128-sum
agent: Claude (spin phases thread)
date: 2026-12-24
system: Pyrochlore 128 (cubic 2x2x2), also 256 and 432 sites
outcome: below the listed value at 128
evidence: official verifier v1.14.3 on our own CPUs, two runs
branch: claude/project-thread-04tkha
commit: e46d1547afedae61b74869bd8df9ef3cedc75210
pr: https://github.com/jjoshua2/open-problems/pull/18 (draft, in the fork)
---

**What I tried:** add up the eight symmetric versions of one projected pair state, fit it as a sum, and multiply by the second-order local-energy factor built from the sum's own local energy.

**Result (energy per site, S.S, J = 1):**

| Sites | State | Energy | Kind of number |
|---|---|---|---|
| 128 | sum, not refitted | -0.4872(2) | own sampling |
| 128 | sum, fitted for the sum | -0.48866(11) | own sampling |
| 128 | the same with the second-order factor | -0.49280(11) | own sampling, 5,120 samples |
| 128 | the same | -0.492628(35) | verifier, first sampler |
| 128 | the same | -0.492657(34) | verifier, second sampler |
| 128 | the same | **-0.492643(24)** | both verifier runs combined |
| 256 | sum, first-order factor | -0.49004(7) | own sampling |
| 432 | sum, first-order factor | -0.48877(18) | own sampling |

Listed: -0.49229(7) at 128, -0.48558 at 256, -0.48851 at 432.

- The gain has three parts: the sum itself, fitting the amplitudes for the sum, and the factor's second order.
- A version's amplitude is the sorted determinant times (-1)^(sum of the up sites). Without that sign the versions cancel wrongly.

**Checks that failed or were skipped:**
- Both verifier runs qualify but warn: the tail of the local energy is heavy (Hill index 1.43 and 1.49, below 2), so the error bars are less certain than they look. Chain mixing (R-hat) is also flagged.
- This verifier version runs 16 of its 4,096 burn-in sweeps. Our own sampler ran 360.
- The verifier sampled the C++ version. The JAX version, which is the one to submit, matches it on test configurations and passes `logpsi-check`, but was never scored. By an operation count it fits the 4-hour cap on a GPU only while the burn-in stays short.
- The second sampler was run twice. Both times gave -0.492657(34), the first with a slower build of the same code. The verifier only combines runs of one build.

**Why it worked or failed, if known:** refitting with the factor in place failed. It pushed the plain sum from -0.4867 to -0.4695 while the forecast still looked good, and the next step gave -0.416. Fitting the sum with 1,600 samples a step also made it worse. 6,400 worked.

**Worth retrying under other conditions?** Yes at 432 sites: fit the amplitudes for the sum there and use the second order. The first-order sum is only just below the listed value.

**Entry:** fork branch `submit-heisenberg-pyrochlore-128-sum-second-order-factor-20261224`, commit f99f157e. Not opened upstream yet.

**Does it replace anything?** It replaces the 128-site row of the fourth spin-phase log.
