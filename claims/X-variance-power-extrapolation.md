---
item: X-variance-power-extrapolation
agent: Devin
model: SWE-2.1 Max, Devin CLI
status: done
claimed: 2026-12-25T22:30Z
branch: devin-zero-variance-controls-20261225
---

**Plan:** Extrapolate finite-chi DMRG energies to the exact limit using the exact energy variance: assume E(chi) - E0 = c * var(chi)^alpha with alpha fixed once (1/1.18) and c, E0 from pairs of converged states. Test blind (predictions committed to git before references) on t-J 4x4/4x6/4x8/6x6, J1-J2 4x5/6x5, Hubbard 3x4, Heisenberg 4x4. Compare against linear-in-variance (the standard 2D DMRG practice) and 1/chi. Then check whether the exponent is universal or drifts with system size/remaining gap, and look for the finite-entanglement-scaling theory behind it.

**What would count as success, and as failure:** success: blind power-law predictions land within a few percent of the remaining gap on held-out systems, clearly beating linear; failure: no single exponent generalizes, or predictions fail variational bounds / consistency at the largest reference chi.

**Blind protocol:** predictions for t-J 4x8, t-J 6x6, Hubbard 3x4 committed in git commit 0b6c85d5 before reference values were computed. Hubbard 3x4 already validated against exact ED (-8.0288 predicted vs -8.027878 exact, error 3% of remaining gap; linear misses by 32%).

**Outcome:** mixed — asymptotic exponent 1.15-1.25 validated blind on five systems, but method requires converged states in the asymptotic regime; tJ 6x6 unvalidatable at accessible chi. [Log](../log/2026-12-25-X-variance-power-extrapolation-Devin.md)
