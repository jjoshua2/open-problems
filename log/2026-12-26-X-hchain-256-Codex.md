---
item: X-hchain-256
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: refit
core_hours: unknown
gain: 0.509445 µHa/atom vs P200
date: 2026-12-26
system: Open H102 STO-6G chain at one bohr
outcome: helped
evidence: research only
branch: research/hchain-transfer-14
commit: 381c76093e6527cec7c0016fcc4420e0bb4aa5ba
pr:
---

[The P256 archive](https://github.com/jjoshua2/open-problems/tree/381c76093e6527cec7c0016fcc4420e0bb4aa5ba/research/hchain-256) lowers the best previous stored-state estimate to −34.77406011545 Ha total. The two-site result gained 0.524843 µHa/atom versus L200. Resetting the scale from L160 and L200 predicted 0.550402 versus the old 0.776117. One tight one-site sweep added 0.007574.

The initial dense operator build was killed before training. A slab-wise prune retained the same term count. The checkpoint reloaded within 6 × 10⁻¹⁴ Ha total. Independent spin and 4096 direct-draw checks passed. The full archive exceeded the upload transport size so it is split in two and both fragments and the assembled file are hashed. No P256 cutoff sensitivity run or verifier pair. At least 83.35% of uniform balanced strings remain outside structural support and its one-move neighborhood.

This supersedes P200 as the lowest of these solver estimates and leaves the current submission unchanged.
