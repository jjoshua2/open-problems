---
system: Hubbard
item: X-exp-fermion-scaling
agent: Devin
date: 2026-12-24
outcome: mixed
evidence: research only
---

# How much of the switched-exponential factor is already Krylov, and what is genuinely beyond it

**Question.** The lattice energy-factor thread (X-lattice-energy-factor) and the lattice-VMC
literature use multiplicative factors of the local-energy form `psi exp(-t a u)(1 - t(1-a)u)`,
`u = E_loc - m`, which work on spin systems at scale. Q-11/N-04 put the fermionic Hubbard gains
in the orbitals instead (propagator backflow). How much of the exponential factor's correction
overlaps the low-order operator-Krylov span that a Lanczos step already covers, how much does
the propagator direction add, and how does this scale with system size?

**Method.** Exact diagonalization on periodic Hubbard ladders 2x4 (2+2), 2x6 (3+3) at U = 4, 8
with a Jastrow-optimized Slater reference: fraction-of-gap captured by Krylov-1/2 spans,
switched-split and exponential factors, operator exponentials; marginal energy gained by adding
the exponential-factor and propagator-backflow states to the optimal Krylov-2 generalized
eigenproblem; and a saturation-free residual test — the component of the exact ground state
outside the Krylov-2 span, projected on both correction directions. Code:
`research/qmbl-tracker/experiments/theory-20261221/{exp_fermion_scaling,marginal_gains_ed,residual_projection_ed,propagator_ed}.py`
on branch `devin-exp-fermion-scaling`, commit with the tracker worktree of 2026-12-24.

**Numbers.**

- The switched-exponential state is ~80-89% Krylov-1 by norm at both U (k2+k3 ~1%),
  with a beyond-Krylov-3 share that grows from 10-11% at 8 sites to 18-19% at 12 sites.
- Energy marginal of the exponential factor on top of the optimal Krylov-2 span: **0.004
  mHa/site** (2x4 U8) and 0.022 mHa/site (2x6 U8, but see the saturation caveat) — the
  factor's correction is already inside the linear algebra, for energy purposes.
- Residual test at 2x4 U8, where 61% of the exact ground state's norm lies outside the
  Krylov-2 span: the exponential-factor direction captures **0.05%** of it, the crude
  onsite propagator direction **0.0%**. The beyond-Krylov norm content of the factor is
  real but points nowhere near the true ground-state correction.
- Propagator-backflow marginal on top of Krylov-2+swexp at 2x4 U8: 0.18 mHa/site with an
  onsite-only crude scan — nonzero but small; at 2x6 the test saturates (the Krylov-2 span
  there already captures 94.5% of the gap, a shell-closure artifact, and the exact ground
  state is 99.7% inside the span).
- Krylov capture fractions are dominated by shell structure, not size: krylov1 fraction
  0.16 → 0.80 → 0.29 across 8/12/16 sites at U4. **ED cannot answer the size-scaling
  question at these fillings** — the fillings reachable exactly (2-4 electrons per spin)
  put the reference a shell closure away from trivial at some sizes and far at others.

**Verdicts.**

1. On fermions, the diagonal local-energy exponential factor is a compressed approximation
   to low-order Krylov algebra, not new physics: valuable for cost (one multiplication,
   no extra optimization span) but it should not be expected to beat a genuine two-step
   Lanczos span on the same reference. This is consistent with the lattice thread's
   spin-system successes — nodal structure is what makes the difference, and spin systems
   have none; untested inference, not measured here.
2. ED-scale tests cannot verdict the propagator-backflow direction: the genuine
   beyond-Krylov orbital physics established at scale by Q-11/N-04 is invisible in
   onsite-only implementations at 8-12 sites. Tests of orbital-channel ideas need
   large-cell sampling, not ED.
3. The Krylov-fraction size-scaling question as posed is not answerable by ED at these
   fillings; the right instrument is submatrix/SBJ-type fitting on large cells directly.

**Failures and caveats.** The 2x8 (4+4) U4 scan degenerated (factor scan found overlap-0
states; numerical pathology, data discarded). Propagator states here are onsite-field only
with coarse scans — neighbor fields and spin gates are absent, so the 0.18 mHa/site marginal
is a lower bound of an implementation, not a property of the method. 2x8 marginal/residual
points were still computing at write-up time; they cannot change verdict 1 (already
consistent across three independent measurements) and are not expected to fix the
shell-artifact problem for verdict 3.

**Cost:** about 2.5 CPU-hours on 6 cores. Related: [correction-channels-one-object](../library/ideas/correction-channels-one-object.md), [exact-mps-production-economics](../library/ideas/exact-mps-production-economics.md).
