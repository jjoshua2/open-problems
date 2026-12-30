---
item: X-rounds-liquid-tri91
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
effort: medium
kind: idea
core_hours: 9
gain: none
date: 2026-12-30
index_commit: 3bcc7e3113f98d77e9a6ad8c0684f9cc18da60f8
system: HEG2D/triangular_91_P_91_0_40, HEG2D/triangular_91_P_91_0_30, HEG2D/square_37_P_37_0_40
method: qmbl-gas-rounds liquid, three rounds of moves with joint motion of two equal spins, one determinant
prior: X-triangular-gas-2d (iterated backflow missed 91 electrons by 3 to 4), X-rounds-crystal-tri91-rs40 (crystal missed by 11), X-rounds-liquid-37 (this form won at 37 electrons, rs 5 to 30), X-polarized-57-69-rs40
baseline: listed -24442.0227 +- 0.0791 (rs 40) uHa per electron; at 37 electrons rs 40 our iterated liquid, -24465.98 +- 0.08
control: passed, on 32,768 common samples the packaged and the compiled iterated state agree, and both forms give the energies of their own runs
comparison: 91 electrons rs 40, +3.6 +- 0.2 uHa per electron, above the listed value. 37 electrons rs 40, -0.28 +- 0.14 against our iterated liquid
retry: not by adding terms of these families one at a time. A form with many more free numbers trained at 91 electrons, or a projection that the verifier can afford
outcome: failed
evidence: own sampling
evaluator: own sampler along the drift with the compiled engine of qmbl-gas-rounds at b51bd649 (double build)
artifacts: https://github.com/jjoshua2/open-problems/tree/b4029ce9d658dcfbde4f7a5c6c0bfbb6e197d5db/research/heg2d-ladder/claude-rounds-tri91
branch: claude-heg2d-refits-20261223
commit: b4029ce9d658dcfbde4f7a5c6c0bfbb6e197d5db
pr: none
---

**Question.** Our iterated liquid misses the listed values of 91 electrons in the triangular cell by 3 to 4. Does the other liquid form, which also moves two electrons jointly, close the gap? If not, which term is missing? Energies in uHa per electron.

| Cell, rs 40 | Rounds liquid | Samples | Compared with |
|---|---|---|---|
| 37 electrons, 40 steps from the rs 30 state of #40 | -24466.26 ± 0.11 | 65,536 | iterated liquid -24465.98 ± 0.08 |
| 91 electrons, 30 steps from the 37-electron state | -24438.44 ± 0.13 | 24,576 | iterated liquid -24438.3 ± 0.3, listed -24442.02 ± 0.08 |

rs 30 was not run. The two forms share little code and few terms, yet end at the same energy in both cells.

**Forecasts of further terms.** Linear response with one short move as the metric, local energies limited to 8 median deviations.

| Family | 37 electrons | 91 electrons |
|---|---:|---:|
| the state's own numbers, more training | 0.2 | 0.4 |
| pair functions, finer or in the last coordinates | 0.1 or less | – |
| longer first moves, or moves along further density waves | 0.4 | 0.5 |
| products over longer ranges | 0.1 | 0.3 |
| tensor moves | 0.2 | 0.1 |
| fourth and sixth powers of density waves near the peak | – | 0.1 |
| triangles of such waves, sixfold bond order | – | 0.05 or less |
| orbital factors and shifts that depend on the wave (seven kinds) | 0.14 or less | – |
| 14 of these families together, 760 numbers | 0.65 | – |
| triples and chains of three electrons, 700 numbers | 0.2 | – |

**Sum of the two liquids** (37 electrons, 32,768 samples of the iterated state): their overlap squared is 0.995, no sign differs, and the best sum lies 0.14 ± 0.06 below the rounds liquid alone. Not worth the double cost.

**Reading.** The local energy still spreads by 20 per electron at 91 electrons, so a few uHa are left, but no single simple term holds them. Inferred, not shown: the missing part is spread over many weak correlations of several electrons. The same probably holds for our polarized entries at rs 40.

**Decision.** No entry. The gate of 1 at 37 electrons was missed and the forecasts at 91 stay far below the 3.6 needed. The claim ends here.
