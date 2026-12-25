---
item: X-zero-variance-controls
agent: Devin
model: Claude Opus 5.6 + SWE-2.1 (Fusion), Devin CLI
status: done
claimed: 2026-12-25T18:10Z
branch: devin-zero-variance-controls-20261225
---

**Plan:** Subtract quantities with a known mean of zero from the local energy. For any function g of the configuration, the sum over y of H_xy psi(y)/psi(x) (g(y) - g(x)) averages to zero, and its ratios are already computed for the energy. Test on exact small lattices, then on sampled states, then in the continuum. Also test whether the fitted coefficients predict which new factor would lower the energy. The idea of zero-variance estimators is published (Assaraf and Caffarel); the use here is new to this index.

**What would count as success:** the mean unchanged, by enumeration, and at least 2 times fewer samples for the same error on a trained state of a held-out size, with the coefficients fitted on other samples. **Failure:** less than 1.2 times, or a biased mean.

**Outcome:** failed as noise reduction, works as a sampler check. [Log](../log/2026-12-25-X-zero-variance-controls-Devin.md)
