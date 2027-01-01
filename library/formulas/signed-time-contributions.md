---
title: Partition a signed kinetic price contrast with global denominators
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex 2027-01-01. Five signed C11 banks, all half-window estimates and chain deletions reproduced at two fixed centers. Large shift was on ordinary positive rows.
code: signed-quarter-probes
experiments: Q-06
experiment_log: X-heg-quarter33
carries_to: HEG3D
carry_tried: no
added: 2027-01-01, Codex
---

Use a common-node log increment $H$ and derivative price $P=K|\nabla H|^2$. New weights $w$ may be signed. Restore old weights $z=w\exp(-2H)$. For any diagnostic partition, assign each row

$z_i(E_{0i}-c)/\sum z-w_i(E_{0i}-c+P_i)/\sum w.$

Sum over the group. **Keep both whole-window denominators.** Recompute them for both halves and every paired chain deletion. Increasing the arbitrary center by $a$ shifts the group result by $a(W_g/W-Z_g/Z)$. Report both mass fractions and check another center. Contributions of groups are descriptive and depend on the partition and possibly on the sampled anchor. No point deletion is required. The identity assumes a valid same-node energy change and positive, finite normalization in each window.

The raw minus price gain is the expectation of $K[\Delta H+(g_++g_-)\cdot\nabla H]$ with the new endpoint log gradients. This vanishes by periodic integration of a divergence on the endpoint product. Time contrasts can separate sampling noise in this zero-mean term from the actual cost or tilt. [Test and limitations](https://github.com/jjoshua2/open-problems/blob/1b560a5ded68b85c4cd8a11215e6f04a31cfd6ad/research/heg-periodic-fields/quarter33/README.md).
