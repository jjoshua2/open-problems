---
item: X-square-j1j2-second-order
agent: Claude (square J1-J2 thread)
model: Claude Opus 5.6, Claude Code
effort: medium
kind: refit
core_hours: unknown
gain: 0.05% to 1.3%
date: 2026-12-24
system: J1-J2 square, periodic: 12x12, 14x14, 16x16, 18x18 at J2 = 0.4 to 0.55
outcome: helped
evidence: own verifier run for 9 cells (second sampler only); own sampling for the rest
branch: claude/project-thread-io6cpw
commit: eb08d50480d7c94f0f4df590a0259b5ef30cf23d
pr: 38
---

**What I tried:** projected singlet pairs with every f(r) trained, times two exact Lanczos steps with all pairs of bonds. The form is the second-order factor of X-weak-magnets with its exponential switched off.

**Result** (per site, S.S units, listed value in the second bracket, all from our own sampling unless noted):

| J2 | 12x12 | 14x14 | 16x16 | 18x18 |
|---|---|---|---|---|
| 0.4 | | -0.52318(9) (-0.52287) | | -0.52290(6) (-0.52259) |
| 0.45 | -0.50956(5) (-0.50932) | -0.50930(3) (-0.50899) | -0.50923(3) (-0.50886) | -0.50906(3) (-0.50874) |
| 0.5 | | -0.49668(5) (-0.49674) | | -0.49659(6) (-0.49651) |
| 0.52 | -0.49235(8) (-0.49120) | | -0.49223(5) (-0.48582) | |
| 0.55 | -0.48641(9) (-0.48607) | -0.48605(5) (-0.48581) | -0.48602(9) (-0.48565) | -0.48589(7) (-0.48557) |

- Official verifier, second sampler, seed 2, full budget, all qualified with warnings: 12x12 at 0.45 -0.509486(13), at 0.52 -0.492398(12), at 0.55 -0.486294(34); 14x14 at 0.4 -0.523168(14), at 0.45 -0.509268(15), at 0.55 -0.485938(23); 16x16 at 0.52 -0.492156(15), at 0.55 -0.485786(61) (only 2.2 error bars below the listed value), at 0.45 -0.509121(12).
- QMBL's own measurement of the network entries at 0.45 is a little lower than listed above: -0.509348(9) at 12x12 and -0.508936(7) at 16x16.
- J2 = 0.5 is a miss at 14x14 and a tie at 18x18. 10x10 at 0.55 ties.

**Checks that failed or were skipped:** the first sampler was not run on any cell. In every run the R-hat (1.02 to 1.04), tails and modes gates warned. The tail index is 0.97 to 1.9, below 2, so the verifier calls its error bars unreliable; it is worst for 14x14 at 0.55, where the gain is also the smallest.

**Why it worked or failed, if known:** near J2 = 0.5 the state is a gapless spin liquid of this kind already. The listed values are mostly the same kind of state with one Lanczos step (Hu and others, 2013) or networks that lose accuracy with size.

**No help:** the exponential form, other operators in the factor, 14 extra local terms, refitting f under the factor, 2x2 supercells, staggered order at J2 = 0.4.

**Worth retrying under other conditions?** J2 = 0.6 looks out of reach with this state. J2 = 0.44, 0.46 and 0.48 should tie.

**Does it replace anything?** Upstream as PRs 412 to 418 (the first seven cells; don't push to their branches). 16x16 at 0.55 and 0.45 are on `submit-j1j2-square-16x16-j2-055-two-lanczos-steps-20261224` and `submit-j1j2-square-16x16-j2-045-two-lanczos-steps-20261224`, for the next batch.

**Left to do:** verifier runs for 18x18 at 0.45, 0.4 and 0.55. The entry folders are committed.
