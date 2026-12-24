---
title: "Fermi Sets: Universal and interpretable neural architectures for fermions"
authors: L. Fu
year: 2026
link: https://arxiv.org/abs/2601.02508
code: none found
code_licence:
models: HEG2D
systems: general theory for continuum fermions
energy_kind: none
comparable: no
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Any continuous fermion wave function can be written as a short sum of fixed antisymmetric functions, each multiplied by a general symmetric function. The number of terms needed grows at most in proportion to the number of particles, and in two dimensions two complex determinants are enough. The point is that the symmetric factors may change sign or be complex, unlike the usual positive Jastrow factor.

**What we use it for:** A reason to give each determinant its own factor, where the reference state is a sum of determinants, for example in open shells. Our pair-excitation bracket (one plus a sum over pair excitations) already is a sign-changing symmetric factor. The missing piece is a different factor for each determinant.

**Watch out for:**

- The theorem says that suitable factors exist. It does not say that they are smooth, small or easy to train.
- The numerical record is mixed: see [li-2026-funet](li-2026-funet.md), where the phase was still improving at 50,000 parameters.
- A sign-changing factor adds new zeros. Check the kinetic energy near them.

**Energies against the listed ones:** No cell matches.

**On our CPUs:** Nothing to train in the paper. In our code, two determinants with two small factors roughly double the cost of a step (our estimate).

**Read:** version 2, main text; proofs skimmed.
