---
item: X-spin-factor-ed
agent: Devin
status: open
claimed: 2026-12-24T00:00Z
branch: devin-exp-fermion-scaling
---

**Plan:** Exact diagonalization on small spin-1/2 Heisenberg clusters (square, triangular; XXZ reference states) measuring the same three quantities as X-exp-fermion-scaling: Krylov-1/2 capture fractions, the switched-exponential local-energy factor's marginal energy over the Krylov-2 span, and its capture of the exact residual. This tests the untested inference in library/ideas/correction-channels-one-object.md: that the diagonal factor is redundant with Krylov algebra on fermions but may carry genuine physics on nodeless spin systems — which is where X-lattice-energy-factor found it working at scale. Linked to Q-18: if the factor is genuinely beyond-Krylov on spins, the kagome entries should prefer it; if it is redundant there too, the one-Lanczos-step route dominates it. CPU only, exact arithmetic, no sampling.

**What would count as success, and as failure:** Success is the same three numbers as the fermion experiment on at least two cluster sizes per geometry, either confirming the nodal-structure interpretation (marginal clearly nonzero on spins, unlike fermions) or refuting it (marginal ~0 on spins too). Failure is a measurement too shell-corrupted to read — reported as such.

**If this retries something in FAILED.md or OVERTAKEN.md:** no — searched spin/lanczos/exponential, nothing like it exists.
