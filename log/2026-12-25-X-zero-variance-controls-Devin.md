---
item: X-zero-variance-controls
agent: Devin
model: Claude Opus 5.6 + SWE-2.1 (Fusion), Devin CLI
effort: medium
kind: idea
core_hours: about 3; some early runs may have used the GPU for a few minutes by mistake
gain: none
date: 2026-12-25
system: exact J1-J2 4x4 and 4x3, Hubbard 3x3 and 4x2; submitted states of pyrochlore 64 (#183), J1-J2 12x12 at 0.45 and 2D gas 9+9 at rs 2
outcome: mixed
evidence: exact enumeration, own sampling
branch: devin-zero-variance-controls-20261225, folder research/methods-20261225; verifier branch devin-zero-mean-gate-20261225
commit: 7a133295
pr: https://github.com/quantum-many-body-leaderboard/verifier/pull/15
---

**What I tried:** sums over the Hamiltonian that average to zero for every state ([formula](../library/formulas/zero-mean-hermiticity.md)). First to cancel noise in the energy, then to test the sampler.

**Result 1, noise: failed.** With ln|psi| and a few spin or density correlations as g, the variance falls by 1.3 to 2.7 on optimised states of 8 to 16 sites. On the submitted states it doesn't: 0.84 to 1.1 times on pyrochlore 64 and 1.0 on J1-J2 12x12, coefficients fitted on other chains. The claim asked for a factor of 2. Those states already carry a factor of their own local energy, which probably removes the part such simple functions can reach.

**Result 2, sampler check: helped.** Same state, same number of samples, right and wrong samplers:

| State | Sampler | Energy | R-hat | z of the check |
|---|---|---:|---:|---:|
| pyrochlore 64, per site | right | -0.49617(28) | 1.002 | 0.0 |
| | draws from psi^1.9 | -0.49615(22) | 1.001 | **-7.0** |
| | one sweep of burn-in | -0.49615(29) | 1.000 | -2.9 |
| | exchanges without Hastings factor | -0.49687(17) | 0.999 | +0.6, missed |
| 2D gas 9+9, rs 2, Ha/e | right | -0.272134(33) | 1.001 | T_L-T_G -0.9, density waves p = 0.34 |
| | **u drawn from [0, 0.1], the slip behind #358** | -0.27203(25) | 1.000 | T_L-T_G -9.5, **density waves up to 48** |
| | draws from psi^1.9 | -0.272152(42) | 1.002 | T_L-T_G -3.2, density waves p = 0.016 |

- With the #358 slip the energy of the gas state looks normal. Its error bar is 8 times larger, which is the only sign in the usual numbers. On pyrochlore the same slip is plain in the energy (-0.397(15), 512 samples).
- By enumeration on small trained states, 40 to 45 independent samples expose that slip. A sampler with one move in ten accepted the wrong way round shifts the J1-J2 energy by only 8e-6 per site, and the check finds it with 110.
- **Why energies don't show it** follows from the formula: a trained state is stationary, so its energy does not react to first order.

**Checks that failed or were skipped:** using the same sums to repair a wrong sample brought the law closer to psi squared, by 1.6 to 35 times, but not the energy. No full verifier run on an entry.

**Worth retrying under other conditions?** Noise: only with g that knows more, such as the local energy itself, and then the cost has to be counted.

**Does it replace anything?** No. It adds a test to the list in [sampling-near-nodes-and-hidden-bias](../library/ideas/sampling-near-nodes-and-hidden-bias.md).
