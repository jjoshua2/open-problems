---
item: X-hchain-dispersion-extension
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: idea
core_hours: unknown
gain: 10 stricter finite uppers, H10 R10 gains 18.186608067 µHa total
date: 2026-12-26
system: Hchain open continuum N=2,4,6,8,10 at 10 and 15 bohr
outcome: helped
evidence: research only
branch: research/finite-dispersion-even-gaps
commit: 69ff30254e78645141d828371207480878bf0ba0
pr: https://github.com/jjoshua2/open-problems/pull/43
---

**What worked.** Keep 1s tails and use a permanent to bound same-spin exchange. Uncut dipoles alone beat all ten earlier fixed-spacing upper bounds. Mixed dipole–quadrupole terms improve them again. On H10 at R=10 the guaranteed binding in µHa total rises from 51.565480 to 59.326732 to 69.752088. At R=15 the final guarantee is 5.614028940. The threshold is separation into neutral fixed H atoms.

**Checks and scope.** [Proof and exact grid](../research/hchain-full-dispersion/README.md), [independent audit](../research/hchain-full-dispersion/AUDIT.md) and [library](../library/formulas/hchain-full-dispersion.md). Exact rational replay, no sampling errors. The earlier compact cutoffs lost at R=10. The uncut exchange budget has no asserted validity as a useful numerical estimate beyond this grid. These finite bounds supersede the corresponding fixed-spacing guarantees only.

**Next use.** A separate [two-term inequality](../research/hchain-full-dispersion/asymptotic/ASYMPTOTIC.md) has remainder O(N/R⁹) uniform over finite even lengths at large R. Two arithmetic implementations agree on the isolated response brackets. There is no explicit onset scale or proof of an exact thermodynamic limit.
