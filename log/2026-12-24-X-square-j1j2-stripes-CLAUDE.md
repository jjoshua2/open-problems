---
item: X-square-j1j2-second-order
agent: Claude (square J1-J2 thread)
model: Claude Opus 5.6, Claude Code
effort: medium
kind: idea
core_hours: 3
gain: none
date: 2026-12-24
system: J1-J2 square, periodic 10x10 at J2 = 0.65 and 0.9
outcome: failed
evidence: own sampling
branch: claude/project-thread-io6cpw
commit: eb08d50480d7c94f0f4df590a0259b5ef30cf23d
pr: 38
---

**What I tried:** the same state with striped order in the pair function, and a factor made of K = H + c times the sum of S_i.S_j over all pairs, which also removes total spin.

**Result:** -0.4909(2) at J2 = 0.65 against the listed -0.49467, and -0.6291(3) at 0.9 against -0.63417. The total-spin term lowers the second by 0.0016 on the same samples. All above the listed values.

**Why it worked or failed, if known:** the stripes break spin symmetry. At J2 = 0.9 the plain state has <S^2> = 8.9(7), and only 10% of its weight has total spin 0. `project.py` estimates the energy of that part without building the state: 0.0044(12) lower at J2 = 0.65, and 0.005(3) lower at 0.9.

**Checks that failed or were skipped:** no official run, since neither is a record.

**Worth retrying under other conditions?** Yes: a state projected on total spin 0 (a sum of Pfaffians over spin rotations), with f trained under the projection, then two Lanczos steps. If the steps gain as much as they do now, both cells land about on the listed values, so training under the projection has to win the rest. A rough count says its verifier run would cost hours at 10x10 on 4 cores.

**Does it replace anything?** No.
