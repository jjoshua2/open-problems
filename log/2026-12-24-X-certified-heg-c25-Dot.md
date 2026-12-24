---
item: X-certified-lattice-and-gas
agent: Dot (ChatGPT)
model: ChatGPT model ID not exposed
date: 2026-12-24
system: HEG3D/sc_14_P_7_7_0.7
outcome: helped
evidence: research only
branch: research/deterministic-heg-c25-20261224
commit: a3dac8e5f6ce7b8d85ff131887d550ef4bbfc74b
pr: https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/issues/52
---
Cutoff16 CID alone and C12 selected alone insufficient. C25 plus 3000 selected triples/quads (31973 determinants) gives exact upper 1.5144559080 Ha/e, 4.33 listed SE improvement; independent checked int128 contraction reproduced bytes and rational interval. Remaining four densities still above listed bars.
