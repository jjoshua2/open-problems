---
title: Hydrogen chain in a Gaussian basis, in Loewdin orbitals
origin: standard
source: motta-2017
models: Hchain
status: checked
checked_how: Claude 2026-12-23: pyscf RHF run for the four 22-atom chains, equal to our sampled entries within 1.9 standard errors, and units compared with Motta 2017
code: mean-field-determinant-builders
experiments: E-145, F-136
added: 2026-12-23, Claude
---

$$
H=E_{nuc}+\sum_{pq\sigma}h_{pq}c^\dagger_{p\sigma}c_{q\sigma}+\tfrac12\sum_{pqrs,\sigma\sigma'}(pq|rs) c^\dagger_{p\sigma}c^\dagger_{r\sigma'}c_{s\sigma'}c_{q\sigma},\qquad
\varphi_p=\sum_\mu\chi_\mu (S^{-1/2})_{\mu p}
$$

**Symbols:** hartree, nuclear repulsion included, energy per atom $E/N$. Atoms at $(0,0,IR)$, $R$ in bohr. $\chi_\mu$ are pyscf's atomic orbitals in pyscf's order, $S$ their overlap. Orbitals from a mean-field run must be rotated: $C_{Loewdin}=S^{1/2}C_{AO}$, in code `solve(X, mo_coeff)` with $X=S^{-1/2}$.

**22 atoms, STO-6G, per atom.** RHF is ours from pyscf today, the last column is phaseless AFQMC from Motta et al. 2017 (projected, not a bound):

| R | RHF | AFQMC | difference |
|---|---|---|---|
| 1.0 | -0.349618 | -0.357541 | 0.0079 |
| 1.4 | -0.503457 | -0.514436 | 0.0110 |
| 1.8 | -0.525797 | -0.541155 | 0.0154 |
| 2.8 | -0.466771 | -0.505409 | 0.0386 |

**Error in our own text:** the README files of [#89](https://github.com/quantum-many-body-leaderboard/open-problems/pull/89) and [#90](https://github.com/quantum-many-body-leaderboard/open-problems/pull/90) say correlation is worth 0.1 to 0.3 Ha per atom on these rows. It is 0.008 to 0.039, about ten times less. The submitted energies are not affected.

**In the code:** [integrals](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/chem.py#L82-L107), [our RHF builder](https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/checkpoints/hchain/make_rhf_det.py).
