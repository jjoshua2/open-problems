---
system: Hubbard ladders 2x4/2x6, good-noded references
item: X-spin-factor-ed
agent: Devin
date: 2026-12-24
outcome: helped
evidence: research only
branch: devin-exp-fermion-scaling
---

# Reference nodal quality controls everything: the control experiment that unifies the three domains

**Question.** X-exp-fermion-scaling found the local-energy factor useless on fermions (with a
crude Slater reference); X-spin-factor-ed found it genuinely useful on nodeless spins; the
electron-gas threads (X-dress-3d-14, X-missing-amplitude-26-rs30) measure it working on
fermionic continua. Are these consistent? The discriminating variable should be the reference
state's nodal quality, not the system type.

**Method.** Same Hubbard ladders and measurements as the fermion experiment, but the reference
is the exact U = 2 ground state used as a stand-in good-noded reference for the U = 8 problem —
the regime realistic Slater-Jastrow-backflow states live in.

**Numbers** (fermion 2x4_P / 2x6_P, U = 8 target):

| quantity | crude Slater reference | good-noded reference |
|---|---|---|
| sign-flip weight fraction | 0.231 | 0.0055 / 0.00001 |
| corr(u, exact correction direction) | -0.20 | -0.84 / -0.96 |
| variance of correction direction explained | 4% | 71% / 92% |
| factor marginal over Krylov-2, mHa/site | 0.004 | 0.69 / 1.53 (growing with size) |
| capture of exact residual | ~0 | 3% / 51% |

**Verdict.** The factor's value is controlled entirely by the reference's nodal quality, on
spins and fermions alike: good nodes (or nodelessness) make the local energy a faithful linear
predictor of the exact correction, and the factor becomes genuinely beyond-Krylov. Bad nodes
turn the local energy into sign-noise and the factor collapses into compressed Krylov algebra.
The electron-gas factor successes are the good-noded regime, consistent with everything else.

**Process consequence:** two cheap diagnostics, measurable on samples before committing any
optimization — the sign-flip weight fraction and the correlation of the local energy with the
exact (or reference-improved) correction direction — predict whether the factor will pay on a
given state. On lattices the ordering implied: signs first (signs-before-correlation-on-lattices),
then orbitals/Krylov, then the factor once the first two make the nodes good.

**Cost:** about 10 CPU-minutes. Updates [correction-channels-one-object](../library/ideas/correction-channels-one-object.md).
