---
item: X-gas-kink-audit
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: check
core_hours: 3
gain: 0
date: 2026-12-25
system: all entries on the fork; HEG3D/sc_7_P_7_0_20, sc_7_P_7_0_100, sc_19_P_19_0_20, sc_19_P_19_0_100
outcome: helped
evidence: energies from the entries' own checkpoints, measured with our own sampler and with derivatives by JAX in double precision
branch: claude/project-thread-lvyxf2, folder research/record-book (kink.py, below_exact.py)
commit: de1b9e1b
pr: https://github.com/jjoshua2/open-problems/pull/21 (fork, draft)
---

**What I tried:** An energy below the exact ground state is impossible, so it points to a mistake. I compared the claimed energies of all 436 entries on the fork with our targets (`below_exact.py`), then looked for the cause and tested the other gas entries for it.

**Result:** 14 entries lie more than three sigma below their target. Four of them can't be right, µHa per electron:

| upstream PR | cell | claimed | exact or estimated | kinetic energy hidden on the kinks | claimed plus hidden | listed variational |
|---|---|---:|---:|---:|---:|---:|
| 400 | 7 electrons, rs 20 | -33949.3(11.7) | -32274(5) | 1746(22) | -32203(25) | -32269.0 |
| 402 | 7 electrons, rs 100 | -7844.1(2.9) | -7745.6(1.1), exact | 125(1) | -7719(3) | -7746.5 |
| 405 | 19 electrons, rs 20 | -32247.1(7.9) | -32037(6) | 322(11) | -31925(14) | -32011.0 |
| 407 | 19 electrons, rs 100 | -7741.2(1.1) | -7719.3(1.4), exact | 46(6) | -7695(6) | -7717.6 |

A second measurement with a narrower window gives 1737(37), 136(3), 290(9) and 54(1), so the hidden energies are good to about 10%. With them none of the four beats the listed value. **X-refit-sc7-rs20-muse, X-refit-sc7-rs100-muse, X-refit-sc19-rs20-muse, X-refit-sc19-rs100-muse: please close these entries.** M has the text.

**Why:** the terms use r = |d - L round(d / L)|, the distance to the nearest image, without a cutoff: exp(-(r/w)^2) in the crowding term of the first three, -A exp(-r / 4A) in the cusp term of the fourth. The slope of such a term jumps where the pair is half a cell apart. The second derivative has a delta function there. Neither the Hessian nor a finite difference at random positions sees it, so 64-bit rechecks and crowd tests can't find the mistake. The library page `smooth-periodic-pair-distance.md` has the cure: a smooth periodic distance, or a cutoff factor that goes to zero with its slope.

**How to test a state:** `kink.py instance.json state.py:build params.npz quick` compares the slope on both sides of these planes, 17 seconds at 7 electrons and 4 minutes at 14 on a busy core. A smooth state gives a jump of 1e-10 or less, the four give 1e-3 to 1e-2. Without `quick` it also measures the hidden energy, -1/2 times the mean of jump times pair density on the planes. The verifier's own test of the two kinetic energies (`kinetic_estimators`) sees the large ones only: its noise is a few hundred µHa per electron, because the square of the gradient has heavy tails near the zeros of the state.

**A second mistake in the same four:** the verifier passes the positions as (batch, N * 3). These states expect (batch, N, 3), so `op_verify.py score` stops with an IndexError. One short run of the verifier before opening an entry would have shown it.

**Other gas entries:** one entry for each of the 71 state programs on the fork, 26 programs measured until 04:05 UTC, the rest was not reached. 22 are smooth (jump at most 2e-8 of a slope of order one): most programs of the 2D cells with 21 to 58 electrons, the 3D crystals with 64 electrons and Muse's own later states for 14 electrons at rs 20 and 50. Only the four above have kinks. The 14-electron states of this thread were tested the same way (jump 1.6e-12).

**The other ten below their target:** 113 electrons (2D, rs 30; PR 358, already withdrawn by its author), six 2D gas cells that go 5 to 28 below a size formula or a fixed-node level, two Hubbard cells at t' = -0.5, and 114 electrons (3D) at rs 2 below a published AFQMC value. There the reference is the weaker side.

**Worth retrying under other conditions?** Run `below_exact.py` after every batch of entries. A gate for the verifier that finds such kinks exactly would be a small addition; that is M's call.

**Does it replace anything?** No.
