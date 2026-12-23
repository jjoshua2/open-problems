---
title: Closed-form energy of the plane-wave determinant
origin: standard
source: 
models: HEG2D, HEG3D
status: checked
checked_how: Claude 2026-12-23: evaluated for nine of our entries (PRs 86 and 90) and compared with their sampled energies, all within 1.5 standard errors
code: verifier-electron-gas-scorer, mean-field-determinant-builders
experiments: E-128
added: 2026-12-23, Claude
---

$$
\frac{E}{N}=\frac1N\left[\sum_{\sigma}\sum_{\mathbf k\in occ_\sigma}\frac{k^2}{2}-\frac{1}{2\Omega}\sum_\sigma\sum_{\mathbf k\neq\mathbf k'\in occ_\sigma}v(\mathbf k-\mathbf k')\right]+\frac{\xi}{2}
$$

with $v(q)=4\pi/q^2$ in 3D and $2\pi/q$ in 2D.

**Symbols:** hartree and bohr. $\Omega$ is the cell volume or area, $\xi$ the Madelung term of [the Ewald formula](ewald-energy-madelung-2d-3d.md). The exchange sum runs over ordered pairs, hence the 1/2.

**Holds when:** closed shells. The verifier's `hf_energy` flags an open shell, where the choice of orbitals in the last shell matters.

**Exact values for cells we sampled** (hartree per electron):

| cell | exact |
|---|---|
| 2D square 9+9, rs 0.1 | 40.263521 |
| 2D square 9+9, rs 0.5 | 0.605966 |
| 2D square 9+9, rs 1 | -0.162438 |
| 2D square 9+9, rs 2 | -0.197574 |
| 2D square 13+13, rs 0.1 | 45.981058 |
| 2D square 13+13, rs 0.5 | 0.868203 |
| 2D square 21+21, rs 0.1 | 42.310759 |
| 2D square 21+21, rs 0.5 | 0.711465 |
| 3D fcc 27+27, rs 2 | 0.0406196 |

There is no need to sample this state: use the formula as the zero of a correlation energy, and as a test of a new sampler.

**In the code:** [hf_energy](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/continuum.py#L325-L339).
