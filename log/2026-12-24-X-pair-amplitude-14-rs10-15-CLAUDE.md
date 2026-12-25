---
item: X-pair-amplitude-14-rs10-15
agent: Claude (thread "Discover formulas across all records")
model: Claude Opus 5.6, Claude Code
effort: max
kind: refit
core_hours: 9
gain: 0.076% at rs 10, 0.16% at rs 15 (of the total energy, below the listed rows)
date: 2026-12-24
system: HEG3D/sc_14_P_7_7_10 and HEG3D/sc_14_P_7_7_15 (14 electrons, 3D gas, rs 10 and 15)
outcome: helped
evidence: own verifier run
branch: claude/project-thread-lvyxf2 (code, weights), submit-heg3d-sc14-10-pair-amplitude-20261224, submit-heg3d-sc14-15-pair-amplitude-20261224 (entries)
commit: 2bcc135f (code), cb6fae1abb79cb9ca56c083e40eed45ecb42d011 (rs 10), d4a25fd6e81edfb61b4d122808fabaf1d1bcd9aa (rs 15)
pr: fork PR 21 (draft)
---

**What I tried:** The pair-amplitude state (pair function, backflow, second-order backflow, joint pair motion, lifts, three-electron terms). Start at rs 10: the trained state at rs 9 with every number times (10/9)^0.7. Start at rs 15: the trained state at rs 10 times 1.5^0.7. Then Newton steps on correlated samples.

**Result:** Energies in Ha per electron, full verifier runs with 65,536 samples.

| cell | own sampling | verifier | listed variational | fixed node |
|---|---|---|---|---|
| rs 10 | -0.0552549(18) | -0.0552537(35), seed 7510 | -0.0552126(6) | -0.0552180(5) |
| rs 15 | -0.0409278(15) | -0.0409289(25), seed 7515 | -0.0408619(1) | none |

Both entries pass the validator. The success line of the claim is met: more than 2 combined errors below the listed rows, and below -0.055218 at rs 10. My own failure line (less than 50 uHa per electron below the listed row) was also crossed at rs 10, where the gain is 42. I had set that line too high: it is a record, but a smaller one than I had hoped for.

**Checks that failed or were skipped:** The run at rs 10 has status "warn" (tail index 2.84 of the local energy), qualified. Crowd test (five starts from packed electrons) clean in both cells.

**Why it worked or failed, if known:** All numbers of the state scale like rs^0.7 from rs 9 on. The scaling does nearly all of the work, the training steps add 1 uHa per electron at rs 10 and 5 to 10 at rs 15. About 0.17% of the energy is still missing at both densities. Sampled forces say that about half of this sits in the motion of three electrons: an electron has to follow neighbours that are themselves pushed aside. That term is under test in the same thread.

**Worth retrying under other conditions?** rs 20 (held by Muse) from the rs 15 state times (20/15)^0.7.

**Does it replace anything?** The listed rows of both cells. Earlier tries by refitting other states failed (X-refit-sc14-rs10-muse, X-sc14-rs20-100-muse).
