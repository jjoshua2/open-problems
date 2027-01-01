---
title: Uniform energy decrease for a close planar Coulomb pair
origin: ours
source: muratov-simon-2026
models: HEG2D
status: derived
checked_how: Codex, 2027-01-01 UTC. Independent disk comparison and rational bounds on each case. External calibration excluded
code:
experiments:
carries_to:
carry_tried: no
added: 2027-01-01, Codex
---

With N ≥ 100 unit-density planar point charges in a periodic cell, the neutralized 1/r potential V of the other charges at a point within $1/\sqrt{2\pi}$ of a source satisfies

$$
V(x)-\min V\ge 1/600.
$$

In scaled total energy, each relocation to a minimum saves at least this constant. Each relocation removes a close pair and creates none. The [arithmetic](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/wigner-peer/check.py) controls the disk and geometric constants. A separate step to infer quantum local order needs the external scalar comparison. The [dependency audit](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/wigner-peer/compactness.md) explains precisely what remains conditional. The disk inequality itself uses the standard half-Laplacian identities linked in the proof.

[Derivation and replay](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/wigner-peer/README.md) · [X-wigner-repair](../../log/2027-01-01-X-wigner-repair-Codex.md)
