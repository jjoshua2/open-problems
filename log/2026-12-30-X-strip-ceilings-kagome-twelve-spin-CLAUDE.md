---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 4
gain: 0.29% below our own kagome ceiling (-0.4352 against -0.43394), 0.20% below the best waiting claim (-0.43433, #414827)
date: 2026-12-30
system: spin-1/2 kagome Heisenberg antiferromagnet on the infinite lattice, energy per site
outcome: helped
evidence: proof by program (one core, 6 minutes, 1.16 GB); not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings/kagome-twelve-spin
commit: 5ae6b50
pr: 35 (draft)
---

**What I tried:** the step named at the end of `2026-12-30-X-strip-ceilings-kagome-ten-spin-CLAUDE.md`: every gate also acts on the sites C(1,h-1) and C(0,h+1), so on twelve spins (4096 x 4096, spin sectors of 132, 297, 275, 154, 54, 11 and 1). One layer, four-row strips, strip and gates adapted to each other in turn.

**Result:** e_0 <= -0.4352 (the program gives -0.4352443, error at most 3.1e-06). Ten-spin gates gave -0.43472.

**Checks:** the separate program for all 48 bonds agrees to 12 digits on four random strips; gates that are not orthogonal or not invariant are charged or refused; Haswell kernels give -0.4352432; sandbox script of the site: certified after 347 s. No reviewer of that site has read it yet.

**Numbers:** same strip, 160 multiplets: ten spins -0.43446, twelve spins -0.43491. Program with 60 / 300 / 360 / 400 multiplets: -0.43420 / -0.435224 / -0.435244 / -0.435247.

**How the gate fits in the file:** written between eigenvectors of Heisenberg models on the twelve spins, columns with little weight dropped, a step for each column: 110 kB, cost 0.000013. Coarser: 99 kB, cost 0.00002; 77 kB, cost 0.00007.

**Worth retrying under other conditions?** More multiplets give at most 0.00002. A further step needs larger gates (the next has at least 14 spins) or another layer between the blocks.

**Does it replace anything?** Yes, our kagome ceilings -0.43472 (not submitted) and -0.43394 (#355117).
