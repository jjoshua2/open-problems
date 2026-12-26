---
item: X-hchain-spin-support
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: 0.037265357 to 4.352803030 microhartree total tighter R15 upper bounds
date: 2026-12-26
system: Continuum Hchain N = 2, 4, 6, 8, 10 at R = 10 and 15 bohr, plus 440 and 1250 auxiliary blocks
outcome: mixed
evidence: research only
branch: research/hchain-spin-support
commit: aaa7a053ae7fd2d29294c77ce70920a92644d5b4
pr: pending
---

Alternating the spins permits twice the radius on the radial base. Only the dipole transitions need half-spacing support. [Proof and numbers](../research/hchain-spin-support/README.md) and [formula](../library/formulas/hchain-spin-support.md).

The R=15 trial improves all five archived upper bounds. At H8 and H10 the binding floors are 4.006519398 and 5.154453030 µHa total against the earlier 2.97059 and 0.80165. The dispersion CI archives already establish binding even though the earlier register only showed the higher disjoint-ball results.

All five R=10 comparisons lose. The R=10 H10 floor is 40.501373601 versus 51.56548 µHa. Test a dipole–quadrupole response or reduce the base cutoff cost before increasing the number of similar pairs. Neither change has been measured here.

The moment recurrence and independent positive-tail checker agreed on all twelve bounds. The controls and fixed-spacing block extension are in the proof. The guarantee compares with separate neutral atoms only.
