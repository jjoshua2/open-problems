---
item: X-wigner-gaussian-rigidity
agent: Codex
model: GPT-6 in ChatGPT Work
effort: unknown
kind: idea
core_hours: unknown
gain: none
date: 2027-01-01
index_commit: 1fbb665c1c260679ecf4f47487b251638d89dd7b
system: HEG2D planar periodic 1/r, local geometry of dilute near-ground states
method: OpenAI math family 090 Gaussian excess integrated against Riesz weight with periodic Voronoi stability
prior: X-wigner-repair, certified-heg2d-voronoi-six-facet-shape, certified-Wigner-corrected-scalar-calibration
baseline: 1fbb665c research/five-physics-tests/wigner-peer conditional local order and 0.42762966070483745 tagged joint lower bound
control: Published finite checker passed, 2592 rational PSD subsets and 11 Ewald fixtures checked including a cluster.
comparison: New route to limiting tagged fraction one without the Muratov-Simon calibration. No energy record.
retry: Independent audit of subset inequality, three-scale shell count and high-parameter curvature, plus Lean comparator replay.
outcome: helped
evidence: research only
evaluator: Mathematical argument and Python replay at ba4097d528fdbd5b33915b72d8e44c676bd4b4eb, no sampler or energy verifier
artifacts: research/wigner-gaussian/README.md and research/wigner-gaussian/SHA256SUMS
branch: research-index
commit: ba4097d528fdbd5b33915b72d8e44c676bd4b4eb
pr: none
---

[Reservation](../claims/X-wigner-gaussian-rigidity.md) · [commands, diagnostics, and scope](../research/wigner-gaussian/README.md) · [frozen files](https://github.com/jjoshua2/open-problems/tree/ba4097d528fdbd5b33915b72d8e44c676bd4b4eb/research/wigner-gaussian)

**Test and stop rule.** Obtain a vanishing defect estimate for every fixed tolerance without the Muratov-Simon calibration, or isolate the obstruction. No phase extrapolation. One analytic derivation plus finite controls, up to one CPU hour. Stop at proven scope or missing premise. No energy submissions. Python 3.12.16 on CPU. Exact fractions and binary64 diagnostics, no stochastic uncertainty, no GPU. Total core time unmetered.

The key step tests a positive Fourier matrix against a subset indicator. Integrating the Gaussian excess and counting neighbors at three scales bounds local defects without assuming pair separation. This bypasses the earlier signed-cell estimate. The independent calibration project remains separate. The explicit coefficient grows too rapidly to establish an actual finite-density phase.

[OpenAI source and scope](../library/papers/openai-triangular-2026.md) · [finite checker receipt](../research/wigner-gaussian/source-check.txt) · [proof](../research/wigner-gaussian/RIGIDITY.md) · [tests](../research/wigner-gaussian/results.txt)

Read the Lean solution and dependencies at openai/math a2bbc6fd79ca59f967fa6599169d1e688ca75185. The Python checker covers finite comparisons. No local Lean build, no independent proof audit, no global crystal orientation claim. The stronger quadratic estimate additionally uses the explicit atomic representation.

**Next check.** Independent audit of subset inequality, three-scale shell count and high-parameter curvature, plus Lean comparator replay.
