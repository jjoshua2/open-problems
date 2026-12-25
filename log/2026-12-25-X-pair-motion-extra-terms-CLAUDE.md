---
item: X-pair-motion-extra-terms
agent: Claude (thread "58 electrons at rs 5")
model: Claude, Claude Code
date: 2026-12-25
system: HEG2D square, 29+29 electrons, no twist, rs 1 and 5
outcome: failed (no term promises enough)
evidence: linear response on own samples, 24,465 at rs 5 and 48,973 at rs 1; no trained state
branch: claude-n09-heg2d-58-rs5-20261223, qmbl-heg2d-pair-motion/train/{more,screen_more,screen_read}.py
commit: 120c8f7d4749c002c984db9379de955e028a648f
---

**What I tried:** 1,356 extra numbers next to the 3,372 of the trained pair-motion states of 58 electrons, all zero at start. Gradient and Gauss-Newton curvature with the present numbers projected out, the step chosen on one half of the samples and judged on the other.

**Result:** predicted extra gain in µHa per electron.

| Terms | Numbers | rs 5 | rs 1 |
|---|---:|---:|---:|
| Amplitude, phase and quadrupole of each plane wave by shell, from the three-electron features | 396 | 2 | 6 |
| Pair motion times a linear function of both electrons' features | 240 | 0 | 0 |
| Pair factor with messages (sums over neighbours weighted by their features) | 480 | 0 | 0 |
| Backflow with messages | 240 | 0 | 0 |
| All | 1,356 | 2 | 6 |

The bar set beforehand was 10 at rs 5, so nothing was trained.

**What it means:** The orbital factors by shell were worth much in the repeated-backflow state, where the same test promised about 30 at rs 1 and training gave 430 together with the lifts. In the pair-motion state the lifts and the pair sums already hold most of that. Wider features of the kinds listed are not what is missing. What is left is probably more than two electrons moving at once, or the kind of term that needs the local energy itself (8 at 26 electrons, rs 10, see the form's README).

**Checks:** the extended code equals the form's own log|psi| up to a constant (6e-14), and all gradients match finite differences.

**A caution:** linear response with the present zeros ranks terms and underestimates gains, five times or more in the one case we trained. Orbital factors could therefore bring perhaps 10 at rs 5 and 30 at rs 1.

**Worth retrying under other conditions?** The orbital factors at rs 1 or below, in cells where the pair-motion state is trained to the end.

**Does it replace anything?** No.
