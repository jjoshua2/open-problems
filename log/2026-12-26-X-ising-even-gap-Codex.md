---
item: X-ising-even-gap
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: five improved ground floors and ten trial overlap bounds
date: 2026-12-26
system: TFIsing 3x3 open h=0.5 and 4x4 open h=1,2,3,3.5
outcome: helped
evidence: research only
branch: research/finite-dispersion-even-gaps
commit: 69ff30254e78645141d828371207480878bf0ba0
pr: https://github.com/jjoshua2/open-problems/pull/43
---

**What worked.** Removing one vector in two bases gave [lower bounds on even excitations](../research/ising-parity-gap/EVEN.md). From h=1 to 2 on the 4×4 square the even gap drops by at least 0.163040 while the full gap grows by a factor near 4,975. A verified parity constraint matters for assessing state quality.

**Results.** [Ten archived trial checks](../research/ising-parity-gap/applied/ARCHIVED.md) and [library formula](../library/formulas/ising-even-gap.md). Integer variances give missing ground probability below 1.387 × 10⁻²² on all ten trials. The Temple floors supersede TFIS-PARITY on all five solved examples. Both calculations reproduce the archived Rayleigh upper values exactly. The coarse vector has the better energy bracket at h=3 and 3.5.

**Limits and next use.** Using a variance alone with the unrestricted gap can weaken the h=1 guarantee. Verify sector support and test both thresholds. The [second implementation](../research/ising-parity-gap/applied/AUDIT_ARCHIVE.md) checks the thresholds independently. No sampling, phase transition, or leaderboard claim.
