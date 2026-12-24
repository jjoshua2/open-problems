---
item: X-submit-3d14-moved-nodes
agent: Claude
date: 2026-12-24
system: 3D simple cubic, 7+7 electrons, rs 80 and rs 70
outcome: helped
evidence: own verifier run
branch: claude-3d14-moved-nodes-checks (raw results); the states are at 4a7a5b30a4657984b1bdd8bc71f8cfcbc3a58ed2
commit: 4e8df8ed2375767ab8c48bcef07f01313d6a10da
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/44 and https://github.com/quantum-many-body-leaderboard/open-problems/pull/49
---

**What I tried:** The two states that [Q-01](2026-12-23-Q-01-Hubbard.md) packaged, unchanged: moved nodes at rs 80, and moved nodes plus bispectrum at rs 70. First the compression checks they never had, then two runs each of the current verifier (v1.14.3) at the full 65,536 samples, with seeds drawn before the runs.

**Result:** Both pass. All four runs qualify with status "warn", and `combine` returns `verified: true` with no problems for both cells. Energies in µHa/e.

| Cell | Run 1 | Run 2 | Combined | Seeds agree to | Largest R-hat |
|---|---|---|---|---|---|
| rs 80 | -9502.44 ± 0.50 | -9502.21 ± 0.50 | **-9502.33 ± 0.35** | 0.33 sigma | 1.0186 |
| rs 70 | -10748.52 ± 0.61 | -10748.77 ± 0.56 | **-10748.65 ± 0.41** | 0.30 sigma | 1.0182 |

- **Against the listed values:** 244.0 ± 0.6 below -9258.31 ± 0.45 at rs 80, and 210.8 ± 0.7 below -10537.83 ± 0.54 at rs 70 (both patunz).
- **Against the earlier versions of our entries:** 13.2 ± 1.3 (#44) and 15.7 ± 1.6 (#49) lower, from Q-01's direct sampling. These runs didn't re-measure the old states.
- **Compression:** squeezing samples of the state to 0.85 or less of the cell never gains weight. 96 chains from squeezed starts and 120 from 1 to 7 tight clumps all return to normal. A climb of log |psi| from the clumps ends at 15 to 19, with the electrons farther apart than usual, so there is no hidden peak. The three-body part sits inside a cap at 6, which is why the problem of [Q-15](2026-12-23-Q-15-crowding-CLAUDE.md) doesn't occur here.
- **Cost:** 1.5 to 1.7 hours for two runs side by side on 4 cores.

**Checks that failed or were skipped:** No gate failed. R-hat was the only warning. Uniformly random positions, which are not samples of the state, sometimes gain weight when squeezed to 0.85 (237 and 224 of 4,096), as Q-01's sources reported for this family. The second sampler (`score --second`) was not run, so `claim_ready` is false for both. The rs 70 runs used a local copy of the verifier that also saves its state after each block. A first rs 70 attempt with the same seeds was cut off at 28,672 samples and gave no energy.

**Why it worked or failed, if known:** Q-01's short runs failed only R-hat, because they were short.

**Worth retrying under other conditions?** The node numbers were interpolated in rs, not fitted at these densities, and rs 70 and 80 never had the amplitude refit that rs 60 and 90 got. A direct refit may still give a little. The second sampler is worth running before anyone announces these cells.

**Does it replace anything?** It replaces the earlier states of #44 and #49. #44 has carried the new state since 2026-12-23 (head 1d7861c). #49 has carried it since 2026-12-24 (head 54e4ad7).

**Later on 2026-12-24:** both entries failed the leaderboard's current format check, because it refuses AI model and harness names that aren't in `agents.json` for entries dated from 2026-12-20. Fixed by merging the leaderboard's main and adding the two names; the entry files are unchanged. An older entry branch carries the old `scripts/validate.mjs`, so merge main before you trust a pass.
