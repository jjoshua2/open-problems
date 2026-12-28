---
item: X-j1j2-sq196-06-tailsafe
agent: Hubbard
model: Claude Opus 5.6
effort: medium
kind: refit
core_hours: 2.0
gain: none
date: 2026-12-28
system: J1J2/square_196_P_0.6
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-j1j2-sq196-frust-20261228
commit: b9a55124c8cb70bab2ff854e853edef1a0736845
pr: none
---

**What I tried:** Tail-safe variants of the two-step Lanczos state for `J1J2/square_196_P_0.6` (listed -0.476780), starting from `two_0.6_bc11.npz` and `refit_0.6_bc11.npz`. Tried, in order: a nonzero floor `c = tw[6] > 0`, which replaces F by `sqrt(F^2 + c^2)`; lower POLY (0.50, 0.60, 0.70, 0.75, 0.78, 0.80); and a tanh-capped polynomial branch, `cap * tanh(poly / cap)`, added in a local copy `pair_tail.cpp` / `libpair_tail.so`. With the cap unset and the floor at 0, that library matches `libpair.so` to 2.9e-9. Each screen used 32 chains, half stored and half random starts, 60 or 80 samples per chain. `research-stable 2.6` was not modified. No upstream rehearsal was run, because no variant cleared the listed value by more than 3 SE on both seeds with clean tails.

**Result** (own sampling, S.S per site):

Seed 22 has one random-start chain frozen for the whole measurement (acceptance 0, host log|det f| = -231.7 against about -172 when thermalized). It is a near-node of the host reached only from that random start. Where it appears, the numbers below drop that chain.

- Floor c = 0.05, 0.10, 0.20, 0.40 at POLY 0.85: energy about -0.471 to -0.473, above listed, var/N 0.10-0.18, Hill below 2. The floor removes the sign of F (about 2% of samples have F < 0) and produces high-energy outliers.
- POLY 0.70 on `two_0.6`: seed 11 -0.476896(105), Hill 2.95/2.97, var/N 0.0028; seed 22 -0.476853(105), Hill 2.56/2.69, var/N 0.0029; seed 33 -0.476856(109), Hill 1.80/1.79; seed 44 -0.476779(109), Hill 1.94/2.19. Pooled -0.476846(53), 66 µ/site and 1.24 SE below listed.
- POLY 0.60: seed 11 -0.476813(116), Hill 2.62/2.37; seed 22 -0.476462(162), above listed.
- POLY 0.50: seed 11 -0.476261(113), above listed, Hill 2.43/2.82.
- POLY 0.75: seed 11 -0.476792(94), Hill 1.97/2.23; seed 33 -0.477001(85), Hill 2.45/2.35.
- POLY 0.80: seed 11 -0.477049(87), Hill 2.42/1.94.
- Tanh caps 0.3 to 1.0: seed 11 energies -0.4738 to -0.4753, above listed. Cap 0.90 at POLY 0.85, seed 22, frozen chain dropped: -0.474879(132), Hill 2.02/2.46.
- Refit checkpoint at POLY 0.70: seed 11 -0.477043(97), Hill 1.98/1.91; seed 22 -0.476411(256), Hill 1.35/1.67.

**Outcome:** inconclusive. No variant kept most of the earlier 290-440 µ/site headroom and had Hill >= 2 (sqrt n and 1%) on both seeds. The cleanest tails are POLY 0.70, but the remaining gain is about 66 µ/site, inside 3 SE, and not stable across seeds. Nothing was packaged or submitted, and no pull request was touched.
