---
item: X-wigner-gaussian-energy
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: 53851ebe0a3db6cea64dd7c7506e91b0f9748ea6
system: HEG2D zero-point order and finite floor diagnostic on all 73 planar P rows of BEST_CERTIFIED_LOWER_BOUNDS.csv at 53851ebe
method: Gaussian contact strain, bounded radial vector field and square-box deletion trial, triangular Madelung plus free Pauli comparison
prior: E-485, X-dilute-gas-floors, X-wigner-gaussian-rigidity and square reserve obstruction
baseline: registry CSV blob ec0a73c1bf4349ba2e0a517f56465337e74f8018, scaled localized upper 9/sqrt(rs) on compatible triangular tori
control: Reproduced all 73 shell sums, exact-size thinning and field checks passed. One-sided curvature control failed and both signs are retained.
comparison: Quantum correction of order rs^(-3/2) in stated limits. Simple floor improves 73 historic baselines and 0/73 incumbents.
retry: Check the divergence estimate and square trial independently. A finite retry needs a competitive numerical zero-point coefficient.
outcome: mixed
evidence: research only
evaluator: Mathematical argument and Python replay at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb, no sampler or energy verifier
artifacts: research/wigner-gaussian/README.md and research/wigner-gaussian/SHA256SUMS
branch: research-index
commit: ba4097d528fdbd5b33915b72d8e44c676bd4b4eb
pr: none
---

[Reservation](../claims/X-wigner-gaussian-energy.md) · [commands, diagnostics, and scope](../research/wigner-gaussian/README.md) · [frozen files](https://github.com/jjoshua2/open-problems/tree/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian)

**Test and stop rule.** Positive uniform lower coefficient at the sharp classical reference or a vanishing square trial excess. Report strict ledger comparisons separately in Ha/e. One analytic extension and one exhaustive frozen floor comparison with checks, under one CPU hour. Stop without promoting unaudited results. Python 3.12.16 on CPU. Exact fractions and binary64 diagnostics, no stochastic uncertainty, no GPU. Total core time unmetered.

The square trial stretches a compatible array then removes a fixed number of sites. The radial field pays for its squared norm with near-contact slack. The lower constant is existential. The correction above the classical triangular reference has matching order under the limits in the [derivation](../research/wigner-gaussian/QUANTUM.md). It does not determine the coefficient or a transition density.

[All signed comparisons](../research/wigner-gaussian/floors.csv) · [control outputs](../research/wigner-gaussian/results.txt) · [prior field method](2026-12-25-X-dilute-gas-floors-Claude.md)

The finite screen adds only the free Pauli energy to the triangular reference, with exact interval comparison. Closest miss is 0.000460457765909 Ha/e on square 57 at rs 75. The one-sided strain control missed its 0.2% target because a cubic term is allowed. The symmetric second variation passes against the analytic result. Neither a certified update nor a variational submission follows. Independent review of the quantum argument is pending.

**Next check.** Check the divergence estimate and square trial independently. A finite retry needs a competitive numerical zero-point coefficient.
