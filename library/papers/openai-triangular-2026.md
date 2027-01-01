---
title: An atomic certificate for triangular-lattice universal optimality
authors: OpenAI
year: 2026
link: https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/paper.pdf
code: https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular
code_licence: Apache-2.0
models: HEG2D
systems: Unit-density planar configurations and radial Gaussian interactions
energy_kind: exact
comparable: Classical input for neutralized planar 1/r, no quantum state or finite score
read: part
experiments:
entries:
added: 2027-01-01, Codex
---

OpenAI constructs Gaussian minorants with nonnegative Fourier transform, exact contact on the nonzero triangular sites and zeros at the nonzero dual sites. The explicit high-parameter construction is stronger than mere existence for our purposes.

We inspected the statement and its solution source, then [ran the published finite checker](../../research/wigner-gaussian/source-check.txt). The theorem is an external mathematical input. Its Python checks cover only finite parts. The [Lean scope](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/090.md) does not cover our local or quantum arguments, and we have not rebuilt the development.

See [the subset comparison](../formulas/gaussian-subset-rigidity.md) and [the quantum application](../../research/wigner-gaussian/QUANTUM.md). For planar electrons integrate after neutralization with the three-dimensional Coulomb kernel restricted to the plane. The planar logarithmic problem uses a different weight.
