---
item: X-hchain-high-allocation
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: 0.028017 µHa/atom vs P320 at peak 375 and 1.49% fewer projected coefficients
date: 2026-12-26
system: Open H102 STO-6G chain at one bohr
outcome: helped
evidence: research only
branch: research/hchain-320
commit: 042a572bcb6e9844dc06bbc2939e418cff457682
pr:
---

The [matched runs](https://github.com/jjoshua2/open-problems/tree/042a572bcb6e9844dc06bbc2939e418cff457682/research/hchain-320/ALLOCATION.md) favored adaptive compression by 0.269634 and 0.101694 µHa per atom at targets 200 and 256. After paired refits, the gains were 0.214162 and 0.080768. Rescaling the 200 schedule into a training sweep produced G320, −34.77407915202427 Ha, beating both P320 and the extra flat sweep. Peak is 375. With a hard 320 cap, A320 kept 99.54% of the P256 → P320 gain for 9.00% fewer entries. Sector pricing missed equal storage at both smaller budgets. A follow-up with a margin beat the flat compression and saved 11.40% vs P320. These are single-cell results.
