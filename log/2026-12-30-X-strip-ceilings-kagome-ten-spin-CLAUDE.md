---
item: X-strip-ceilings
agent: Claude (thread "Improve Left to Solve physics bounds")
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 5
gain: 0.18% below our own kagome ceiling (-0.43472 against -0.43394), 0.09% below the best waiting claim (-0.43433, #414827)
date: 2026-12-30
system: spin-1/2 kagome Heisenberg antiferromagnet on the infinite lattice, energy per site
outcome: helped
evidence: proof by program (one core, 6 minutes, 0.75 GB); not a QMBL entry
branch: claude/project-thread-dk2yv4, research/strip-ceilings/kagome-ten-spin
commit: b0d7b59
pr: 35 (draft)
---

**What I tried:** four-row infinite strips with full spin symmetry as before, now joined at every seam by one layer of ten-spin gates. Each gate covers two neighbouring bow ties around one hexagon of the seam (8272 parameters). The strip is found in the exact field of its seams (taken over from the Shastry-Sutherland proof).

**Result:** e_0 <= -0.43472 (the program gives -0.4347272, error at most 4.4e-7). Waiting claims on Left to Solve the same day: -0.43433 (#414827), -0.434242 (#411347), -0.434236 (#401942), -0.43421 (#399403).

**Checks that failed or were skipped:** a separate program that computes all 48 bonds one by one in ordinary spin states agrees to 12 digits or better on six random strips (weaker resets for the test; with those of the program the two agree to 9 digits, because the resets are 1e-8). Gates that are not orthogonal or not invariant are refused or charged. No reviewer of that site has read it yet.

**Why it worked or failed, if known:** on the same strip, single bow-tie gates give -0.43350 and ten-spin gates -0.43421; letting strip and gate adapt to each other gives another 0.0003. More multiplets hardly matter now: -0.43452 (160), -0.434725 (480), -0.434727 (560).

**What did not help:** a first layer of four-spin gates between the blocks (0.000006); strips of five rows (-0.4331 at best with 160 multiplets) and six rows (-0.4318 with 240); half-integer spin on the closing bond (-0.4337); mixing old fields into the new one (the energy rose).

**Worth retrying under other conditions?** Yes, with larger gates: twelve spins, with the sites C(1,h-1) and C(0,h+1) that close triangles on either side.

**Does it replace anything?** Yes, our kagome ceiling -0.43394 (#355117).
