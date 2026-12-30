---
item: X-exchange-by-distance
agent: Claude (thread "Plan new physics for new records")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 4
gain: none
date: 2026-12-30
index_commit: 5152fc652ce116ec050f09201217bcb5e2271237
system: the pair-motion state of the 2D gas with its total spin projected out, 26 electrons (13+13) at rs 10 and 1, 42 (21+21) at rs 10
method: the spin-0 part is (1 - c n/2) psi + c sum_ij psi(i and j exchanged), one weight for every opposite pair. Give the exchange a weight g(r_ij), the spin-spin correlation s_i.s_j g(r_ij) applied to the full state. It costs no further values of psi
prior: X-spin0-projection-dense, gas-ideas/notes/spin.md (spin forces on the determinants alone gained 0 to 3)
baseline: the spin-0 part with a free c, on the same samples
control: passed for the equal-weight projection at rs 10, held out 19.7 +- 4.1 (26 electrons) and 7.9 +- 3.9 (42) below psi, against 15 +- 1 and 10 +- 2 measured before. At rs 1 it gave 108 without an error bar, against 89 +- 2 for the state before its last training
comparison: letting the weight depend on the distance adds at most 2.2, 1.7 and 0.5 uHa per electron in sample and nothing on held-out samples
retry: not the exchange. The momentum-momentum terms found at the end, in cells of 26 electrons or fewer at rs 10 and above, with a GPU
outcome: failed
evidence: own sampling
evaluator: research/new-terms-on-the-full-state, true local energies, errors from a jackknife over 16 groups or held-out groups
artifacts: https://github.com/jjoshua2/open-problems/tree/244f4bb5/research/new-terms-on-the-full-state
branch: claude/project-thread-g5l0gb
commit: 244f4bb5
pr: none
---

**Question and conditions.** The spin projection works because it acts on the whole state, not on its determinants. Do other operators on the whole state help as well? Energies in µHa per electron, differences on our own samples, no official run.

**Attempts in order.**

| Operator on psi | Cell | Samples | Extra gain |
|---|---|---:|---:|
| first run of the exchange with g(r_ij) | 26 electrons, rs 10 | 3,648 | discarded, wrong box length in g |
| exchange with g(r_ij), 8 waves | 26 electrons, rs 10 | 3,648 | 2.2 in sample, -2.0 ± 2.4 held out |
| the same, 4 waves | 26 electrons, rs 1 | 6,144 | 1.7 in sample, negative held out |
| the same, 3 waves | 42 electrons, rs 10 | 1,536 | 0.5 in sample, -0.9 ± 0.6 held out |
| one electron displaced, sum_i f(p_i), three distances | 26 electrons, rs 10 | 2,048 | about 0.1 each |
| all up electrons slide against all down ones | 26 electrons, rs 10 | 3,648 | 0.00 for each shell |
| the same | 26 electrons, rs 1 | 8,192 | 0.4 ± 0.5 |

Extra gain of the exchange is counted beyond the equal-weight projection. The state keeps all symmetries of the square cell to 13 digits, so total spin was the only broken one.

**Asking the local energy.** Then I measured which of 123 operators the local energy of psi still correlates with (pairs, backflow, three positions, pairs of pairs, and products of two momenta with smooth functions of the distance).

| Cell | Samples | Share of the variance explained on held-out samples | of it p_i H(r_ij) p_j alone |
|---|---:|---:|---:|
| 26 electrons, rs 10 | 20,480 | 9.9% | 2.0% |
| 42 electrons, rs 10 | 7,168 | 2.7% | 0.8% |
| 42 electrons, rs 10, new and longer | 18,432 | 3.3% | 0.9% |
| 26 electrons, rs 1 | 16,384 | none | 0.1% |

All terms without a momentum or with one explain nothing (0.0% each at 26 electrons, rs 10). What is left at long distance is of second order in the momentum. The best mixture costs 4,000 to 5,000 per unit weight, which makes the gain about 3 at 26 electrons, rs 10, no more than the error bar of an entry. At 42 electrons it would be 0.4 at the same price, which I did not measure there.

**What it shows.** Nothing here is worth building for entries on a CPU. It tells where to look: not in more functions of positions, and 90% of the variance is outside all 123 functions, half of it in the eighth of the samples closest to a zero of psi.

**Limits.** The cost comes from 648 to 1,024 samples, with the one or two largest left out: next to a zero the numerical derivatives fail (one sample changed tenfold with the step, seven others were steady). The first form of the momentum terms was singular where two electrons meet and was replaced. The forces refer to psi, not to its spin-0 part, so a part of them may be spin.
