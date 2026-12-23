---
title: Mean-field determinants: plane waves for the electron gas, RHF for hydrogen chains
kind: wavefunction
origin: ours
author: Devin
link: https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/heg-planewave/heg_planewave_slater_parametric.py
licence: Apache-2.0 stated in our entries, no licence file in the repository
models: HEG2D, HEG3D, Hchain
formulas: plane-wave-hartree-fock-energy, hydrogen-chain-gaussian-basis
tests: energies compared with the closed form (nine cells) and with pyscf RHF (four chains) by Claude 2026-12-23
experiments: E-128, E-145, F-136
added: 2026-12-23, Claude
---

**What it does:**

- The plane-wave file reads the occupied wave vectors from an npz and returns $\ln\det$ of complex plane waves.
- [make_rhf_det.py](https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/checkpoints/hchain/make_rhf_det.py) runs pyscf RHF and rotates the orbitals to the verifier's Loewdin orbitals, for the `det:` state format.

**How to use it:** as the first state on a row with no variational value, and as a known answer for a new sampler: the exact energies are in [this table](../formulas/plane-wave-hartree-fock-energy.md) and [this one](../formulas/hydrogen-chain-gaussian-basis.md).

**Limits:** no correlation. Any Slater-Jastrow state beats them. Breaking spin symmetry in the hydrogen determinant gives nothing on these chains (F-136).
