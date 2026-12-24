---
title: The error of a chi-limited MPS is geometric, not algebraic
state: supported
models: J1J2
formulas: krylov-residual-variance
code: mps-krylov-compression-test
carries_to: TFIsing, Heisenberg, tJ, Hubbard
carry_tried: no
experiments: X-mps-krylov-compression
added: 2026-12-24, Devin
---

**The idea:** a bond-limited MPS differs from the ground state not by a missing vector in the
full Hilbert space, but by curvature of the representable manifold. Post-hoc Krylov algebra —
add the residual (H - E)|psi> back in — cannot repair a geometric defect.

**Where it stands:** on J1J2 4x4 J2=0.5 at chi 16, the full uncompressed Krylov direction
(H - E0)|psi0> holds only 3.0e-3 of energy gain at its optimal mixing, while doubling chi is
worth 9.5e-2 — thirty times more — even though the state's residual norm is large
(variance 1.19). The residual is energetically shallow: it points almost entirely into
expensive directions. After compression of the correction back to chi 16 the retained gain is
negative. t = 0 is the minimum of the mixing scan, i.e. DMRG at fixed chi already sits at the
variational optimum along the only algebraically available direction.

**Process consequence:** at fixed bond dimension there is no cheap post-hoc corrector for
DMRG output. Resources go further in chi itself, in better orderings, symmetries, or
sweep-time exploration — not in compressing H|psi> products. This is the exact-MPS echo of
[correction-channels-one-object](correction-channels-one-object.md): algebra that is redundant
when the algebra is already solved exactly, valuable only where the representation leaves a
genuine channel open.

**Not tried yet:** whether the ratio exact-gain / doubling-gain grows on larger, less
converged systems (6x6, 8x8 grid running); noise-injected or subspace-expanded sweeps as the
positive alternative; ordering scans as the cheap geometric lever.
