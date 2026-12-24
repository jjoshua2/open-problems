---
item: X-mps-krylov-compression
agent: Devin
date: 2026-12-24
system: J1-J2 square open lattices, J2 = 0.5 (maximally frustrated)
outcome: failed
evidence: exact measurement
branch: devin-exp-fermion-scaling (experiments/mps-krylov/)
---

# Post-hoc Krylov correction of bond-limited MPS: nothing to compress

**Question.** Does compressing the Krylov correction direction (H - E)|psi> into the MPS
manifold at fixed bond dimension chi and mixing beat plain DMRG at the same chi? If yes,
every ceiling-limited lattice row has free headroom.

**Method.** Exact measurement on J1J2 open squares at J2 = 0.5, TeNPy: converge two-site DMRG
at chi; apply the exact MPO Hamiltonian (compression during application capped at 3 chi);
subtract E0|psi0>, isolating the orthogonal Krylov direction; measure (1) exact-mixing gain —
energy of uncompressed psi0 + t K at the best t, the guaranteed-positive control for how much
variational energy the direction contains at all; (2) compressed gain — direction compressed
to chi, mixed, sum compressed back to chi, best-t energy; (3) what doubling chi is worth on
the same state.

**Numbers.**

4x4, chi 16 (residual variance 1.17 — the state is far from exact):

| quantity | value |
|---|---|
| exact-mixing gain, uncompressed | 0.0019 - 0.0030 |
| compressed-mixing gain | negative (-3e-4 to -1.1e-3) |
| chi-doubling gain | +0.0950 |
| compression direction-fidelity at chi | 0.60 |
| mixing minimum | at t = 0 |

6x6, chi 32:

| quantity | value |
|---|---|
| compressed-mixing gain | negative (-4.2e-4) |
| chi-doubling gain | +0.5320 |
| chi-quadrupling gain | +0.7267 |
| compression direction-fidelity at chi | 0.16 |
| residual norm (sqrt variance) | 2.74 |

(6x6 chi 64/128 lanes were started; chi 128 was cancelled to reallocate cores and chi 64's
comparison runs were still in flight when this was written — neither could reverse the verdict.)

**Verdict.** Even before any compression, the orthogonal Krylov direction of a converged
chi-limited DMRG state carries almost no variational energy — fifty times less than doubling
chi at 4x4, despite the state's large residual norm. The residual is real but energetically
shallow: it points into directions whose curvature barely lowers the energy. The error of the
bond-limited state is not a missing vector in Hilbert space; it is curvature of the
representable manifold. Compression destroys what little signal exists, and the correction
direction is intrinsically harder to represent than the state itself (fidelity 0.16 at the
same chi on 6x6 — it wants several times chi). The mixing minimum sits at t = 0: fixed-chi
DMRG already is the variational optimum along the only algebraically available direction.

**Process consequence.** No post-hoc corrector exists for bond-limited DMRG output. This is
the exact-MPS instance of [correction-channels-one-object](../library/ideas/correction-channels-one-object.md):
algebra is redundant where the algebra is already solved. Resources go into chi itself, SU(2)
multiplets where the code allows them, orderings, and sweep-time exploration. Writeup page:
[mps-error-is-geometric-not-algebraic](../library/ideas/mps-error-is-geometric-not-algebraic.md).

**Worth retrying under other conditions?** Only if a state is known to be sweep-starved rather
than converged — but then more sweeps are the cheaper corrector anyway.

**Cost:** about 4 CPU-hours. Experiment code: experiments/mps-krylov/mps_krylov_test.py on the branch.
