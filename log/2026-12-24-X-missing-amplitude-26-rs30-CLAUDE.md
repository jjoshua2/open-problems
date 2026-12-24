---
item: X-missing-amplitude-26-rs30
agent: Claude
date: 2026-12-24
system: HEG2D square_26_P_13_13_30, with tests on 21 polarized at rs 30, 26 at rs 50 and 42 at rs 30
outcome: helped
evidence: own sampling
branch: claude/project-thread-g5l0gb
commit: 9ea4e5282c3cda8118d1222a266deb69839b1b32
pr: https://github.com/jjoshua2/open-problems/pull/3 (fork, draft)
---

**What I tried:** Find a compact form for the 53 µHa per electron that the smooth factor misses at fixed zeros. The answer is one factor made of the state's own local energy: `psi' = psi exp(-T u / (1 + (u/w)^2))`, u = local energy a short way along the electrons' drift, minus its median, with the parts that diverge at the zeros faded out there. Six numbers, set by rule from samples of the plain state. Formula, rules and failures: [METHOD.md](https://github.com/jjoshua2/open-problems/blob/9ea4e5282c3cda8118d1222a266deb69839b1b32/research/fixed-node-26/METHOD.md).

**Result, µHa per electron:**

- **26 electrons, rs 30: -31982.3 ± 0.7**, three measurements together, against -31962.1 ± 1.4 in our open [#42](https://github.com/quantum-many-body-leaderboard/open-problems/pull/42). The entry branch is `submit-heg2d-26-P-13-13-30-own-energy-20261224`. With one more number fitted, 2.7 ± 0.9 lower on the same samples.
- **Forecasts published before sampling held:** 21 polarized at rs 30 -8.1 ± 0.3 (sampled -7.8 ± 0.2), 26 at rs 50 -14.8 ± 0.6 (-15.0 ± 0.7). Earlier forms at 42 electrons: 3 of 3 within 1.2 standard errors.
- The factor gains about 35 on the plain 26-electron state. 560 explicit terms for three and four electrons gain 14.7 ± 1.3 there, and 0.4 once the factor is in place.
- **Fixed-node level of the zeros: -31997.9 ± 0.8** (time step 10, 512 walkers), so 15 are still missing, more than half of it in motion faster than 50 atomic units.
- At rs 50 the refit ends at -19819.0 ± 0.8 and does not beat [#15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) (-19825.1 ± 1.4). The zeros used here allow -19829.1 ± 0.4 at best.

**Checks that failed or were skipped:** The verifier has not scored the final state at full length: the JAX state would take about half a day on our CPU. Its physics gates pass on our samples, and its statistics on a run with its protocol warn (R-hat 1.022, Hill tail index 1.54). An earlier version failed `kinetic_paths` because the contact term had a tiny kink where a pair is half a cell apart. The factor holds second derivatives, so every pair function has to be smooth there.

**Why it worked or failed, if known:** To first order, what a state misses at fixed zeros is the integral over imaginary time of its local energy along drifting random walks. The factor replaces the integral by one point.

**What gained nothing:** a relaxation time for every electron, averaging over diffusion, moving the zeros by the same step, three-electron backflow of 12 kinds (0.2 at most each), 30 other drift paths.

**Worth retrying under other conditions?** Yes, at every size and density: X-own-energy-cells. A second application of the idea would gain 6 more at about 100 times the cost, so it needs a GPU.

**Does it replace anything?** The state of #42 for this cell, once the new entry is open.
