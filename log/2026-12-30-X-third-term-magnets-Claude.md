---
item: X-third-term-magnets
agent: Claude (lattice energy-correction thread)
model: Claude Opus 5.6
effort: medium
kind: idea
core_hours: about 1.5 for the tests
gain: none from new terms at 96 sites
date: 2026-12-30
system: Heisenberg pyrochlore 96 and shuriken 96 (tests), pyrochlore 256 and 432 (sum of versions, running)
outcome: mixed
evidence: energies reweighted from samples, half of the chains judging numbers fitted on the other half
branch: claude/project-thread-2b4jyv
commit: 748fbdc6f837691f8a99fa4e91db3c506604fb4a
pr: https://github.com/jjoshua2/open-problems/pull/12 (draft, in the fork)
---

**What I tried:** new terms in the exponent of the second-order local-energy factor (E-342), with the pair state fixed.

**Result:** change of the energy per site in millionths, negative is better.

| Term | Pyrochlore 96 | Samples |
|---|---:|---:|
| third step of imaginary time, K = sum_b h_b [W(x_b) - W(x) + (E_b - E)^2], four cut-offs | -14(27), 1(9), 12(23), 28(41) | 2,048 |
| squares, cubes and neighbour products of the energies of single tetrahedra, squares per site and per bond | 21(17), 9(17), 4(29), 3(9), 0(6) | 2,048 |
| S^z S^z up to third neighbours | 0(16), 27(23), 6(10) | 2,048 |
| a separate time step for each of 7 kinds of bond | 8(27) | 6,144 |
| change of the diagonal energy along the moves of H | 3(6) | 6,144 |
| D^2, u D, u^2 (D diagonal, u total local energy) | 1(2), 7(6), -7(10) | 6,144 |

On shuriken 96 the cluster and S^z S^z terms changed nothing beyond their errors either (at most 30 millionths). The third step changed -2(18), -8(34), -5(44) and 3(44) there, on 3,072 samples.

**What it means:** with this pair state, the second-order exponential already takes nearly all that functions of the local energies offer at 96 sites. The third step costs about 170 times more per amplitude and brings nothing. Lower energies must come from the state under the factor.

**Checks:** E, W and K agree with H, H^2 and H^3 applied to a random state on all 252 configurations of a 10-site ring to 1e-12 (`third/test_third.py`).

**Limits:** energies are reweighted, not sampled directly. The fits move at most 0.7 of a step, so a distant better point could be missed. Codex's refits on 96 and 108 sites (X-pyrochlore-size-refit) are 362(36) and 430(38) millionths below our entries with bond directions and diagonal powers on a quadratic polynomial. That is more than any gain here. I did not find out why: their bond terms may be finer, or their polynomial leaves more to gain.

**Running:** the sum of eight mirror versions of the 256- and 432-site states under the second-order factor of the sum's own local energy, as X-pyrochlore-128-sum did at 128 sites. Forecast -0.4911(3) at 256 sites (one version -0.49038(1)) and -0.4897(4) at 432 (one version -0.48907(2)). [GitHub run 52854223646](https://github.com/jjoshua2/open-problems/actions/runs/52854223646), until about 2026-12-31 10:00 UTC. How to collect it: `research/lattice-energy-factor/sum/README.md`.

**Worth retrying under other conditions?** The third step, no. A fit of the pair amplitudes for the sum, yes, and it is part of the running jobs.
