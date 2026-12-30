# Which open problems have no verifier

Counted on 2026-12-30 from the 1,474 instances in `data/progress.csv`. QMBL's verifier can measure 781 of them. The other 693
are listed here, with what the [research verifier](https://github.com/jjoshua2/verifier) can do about them. Nothing on
this page is an official measurement. QMBL accepts an entry of a new kind only when its own verifier covers it.

| Kind | Rows | In the research verifier | What a scorer still needs | Reference energies | Room for our states |
|---|---:|---|---|---|---|
| Quantum dots (`QDot2D`) | 80 | yes, since 2.8.0 | nothing | closed forms at two frequencies, oscillator determinants | see [coverage](../qdot/coverage.csv) |
| `Holstein` | 29 | draft, branch `claude-boson-lattices-20261230` | a second full pair on a larger row | certified to 1e-12 on 4 and 6 sites | little: 18 single-electron rows already hold our exact values, 11 others are DMRG or ED |
| `HubbardHolstein` | 43 | same draft | the same | exact diagonalisation up to 8 sites | **29 rows have only an approximate embedding energy and no state at all**. On the open 32-site row at U 1, w 5, g 4 we are below the DMRG |
| `BoseHubbard` | 8 | same draft | the same | exact diagonalisation up to 9 sites | none yet: our certified states are 4 to 29 percent above neural states |
| Atoms, all electrons, no basis | 33 | no, but near | see the plan below | exact one- and two-electron energies, tables for light atoms | many listed states are variational, good ones exist for light atoms |
| Molecules, all electrons, no basis | 253 | no, but near | the same code as atoms | H2, LiH, near-exact tables | the biggest group. 208 of these 286 rows have elements up to neon and at most 20 electrons |
| Atoms and molecules with a pseudopotential | 146 | no | the nonlocal part of the potential, a quadrature over angles, and the published tables of each of five potentials | published values only | unknown |
| Atoms and molecules in a Gaussian basis | 30 | partly: the hydrogen code is general | integrals of heavier elements (pyscf), basis sets | full CI for the small ones | small, mostly solved |
| Hydrogen chains in a large basis | 52 | mostly: matrix product states since 2.10.0, sampled states in up to 128 orbitals | a check row by row | DMRG | see the hydrogen logs |
| Hydrogen solids (`Solid`) | 11 | no | the electron gas's periodic sums with fixed protons | few | unknown |
| Spin chains of 100 sites, J2 0.1 to 0.6 | 5 | no | a bond list for a chain. The spin code does the rest | DMRG, exact at J2 0.5 | none, DMRG is close to exact |
| 24-site Hubbard chain with 10 and 8 electrons | 1 | no | unequal numbers of up and down electrons on a chain | DMRG | none |
| 576-site kagome and 144-site triangular cylinder | 2 | no | two cluster shapes | none | unknown |

The first order proposed was phonons and bosons, then atoms and molecules. The count supports it for effort: the first
three kinds share one small module. By size the next step is clear: **286 all-electron rows** need little new code.

## Plan for atoms and molecules

`qrec_verify/molecule.py` scores hydrogen in open space. Its potential, both Laplacians, the samplers and the checks already take
any nuclear charges and positions. What is missing for all electrons:

1. Read `Atom` and `Molecule` instances: elements, positions in bohr, charge, spin. Refuse every variant (a pseudopotential,
   a frozen core, a basis) by name.
2. Start electrons around nuclei in proportion to charge, with spins shared between atoms, at a width of about 1/Z for the
   inner ones.
3. Step sizes. One Gaussian step for every electron is poor when Z is 10 and more: inner electrons need 1/Z, outer ones 1. Mix two or
   three widths in one symmetric proposal, and move single electrons in the second sampler.
4. The finite-difference step near a nucleus must shrink with the distance, as `quantum_dot.fd_step` does for pairs.
5. Checks: E = -Z^2/2 at every point for one electron, helium against -2.903724377, a Hartree-Fock determinant of the instance
   itself against pyscf, the cusp at each nucleus (a missing one gives a 1/r tail in the local energy), and a state that
   hides electrons in a narrow well at a nucleus. A lower bound that needs no trust: N independent electrons in the
   field of the united atom, which the [united-atom certificate](https://github.com/jjoshua2/verifier/tree/molecular-united-atom-lower-certificate) already proves.
6. Then a full pair on a light atom with a published near-exact state before any molecule.

Heavier elements (30 rows above neon) follow only if step 3 mixes well. Pseudopotentials come last: they need a random or fixed
quadrature inside each atom, and each of the potentials must be copied from its source.

## Corrections to older notes

- A cutoff in the number of phonons does not need a declaration or a check of the state above it, as the
  [Holstein plan](../../log/2026-12-24-O-41-MUSE.md) proposed. Cutting the state in the sampler and in the local energy together gives the
  energy of the cut state, an upper bound. Only a cut in the sampler alone is dangerous.
- The single-electron Holstein values in this index are already on the leaderboard since 2026-12-17.
