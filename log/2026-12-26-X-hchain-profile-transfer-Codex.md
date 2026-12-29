---
item: X-hchain-profile-transfer
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: 0.030139 µHa/atom vs P320 at peak 379, with 1.50% fewer projected coefficients
date: 2026-12-26
system: Open H70 and H102 STO-6G chains at 1, 1.4 and 1.8 bohr
outcome: helped
evidence: research only
branch: research/hchain-320
commit: 7b7d7aba78022f2de29c225a97337f74135f1b5c
pr: 46
---

H102 at one bohr reached −34.774079368490 Ha or −0.340922346750 Ha per atom, 0.030139 µHa per atom below P320 at peak 379 with 1.50% fewer projected coefficients. After polishing, the sine schedule beat the matching flat continuation by 0.030154 µHa per atom and the learned schedule by only 0.000432. Tightening the operator thresholds preserved the order. Under a strict 320 cap, the extra flat sweep followed by polishing finished 0.00001470 µHa per atom above P320.

[Both transferred schedules](https://github.com/jjoshua2/open-problems/tree/7b7d7aba78022f2de29c225a97337f74135f1b5c/research/hchain-profile-transfer) beat flat sweeps at smaller measured sizes on H70 and H102 at 1.4 bohr and on H70 at 1.8. The sine rule uses only length and a budget to set the interior ranks. At 1.4 it beat the previous polished sources by 0.017852 and 0.045838 µHa per atom. The additional flat sweep worsened both. At 1.8 the learned and sine schedules were within 0.000005 µHa per atom of each other under both scoring cutoffs. We saw higher peaks and no clear evidence for lower runtime. Single trajectories and approximate operators. No leaderboard evaluation.
