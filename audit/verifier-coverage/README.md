# Which open problems have no verifier

Counted on 2026-12-30 from the 1,474 instances in `data/progress.csv`. QMBL's verifier can measure 781 of them. The other 693
are listed here, with what the [research verifier](https://github.com/jjoshua2/verifier) can do about them. Nothing on
this page is an official measurement. QMBL accepts an entry of a new kind only when its own verifier covers it.

| Kind | Rows | Covered | Where | What is missing |
|---|---:|---:|---|---|
| Quantum dots (`QDot2D`) | 80 | 80 | research verifier 2.8.0 | nothing |
| `Holstein` | 29 | 29 | [#37](https://github.com/jjoshua2/verifier/pull/37), matrix product states in draft [#49](https://github.com/jjoshua2/verifier/pull/49) | nothing |
| `HubbardHolstein` | 43 | 43 | #37, draft #49 | nothing. A 32-site pair passes, and [two on 504 sites](boson-mps/README.md) |
| `BoseHubbard` | 8 | 8 | #37, draft #49 | nothing |
| Atoms and molecules, all electrons, no basis | 286 | 286 | [#38](https://github.com/jjoshua2/verifier/pull/38) | nothing. Helium and [argon](trained/README.md) pass full pairs. Draft [#55](https://github.com/jjoshua2/verifier/pull/55) makes the [check for hidden weight](hidden-weight/README.md) stricter |
| Hydrogen solids (`Solid`) | 11 | 11 | [#39](https://github.com/jjoshua2/verifier/pull/39) | nothing. A trained 16-atom state passes a pair |
| Spin chains of 100 sites, 24-site Hubbard chain, 576-site kagome, 144-site triangular cylinder | 8 | 8 | [#40](https://github.com/jjoshua2/verifier/pull/40) | the row of the cylinder does not say how its ends are cut. Zigzag ends are assumed, so its results are marked `provisional`, are not compared with the listed energies and are never ready for a claim |
| Atoms and molecules in a Gaussian basis | 30 | 30 | [#41](https://github.com/jjoshua2/verifier/pull/41) | nothing. A full-CI beryllium state passes a pair with draft [#47](https://github.com/jjoshua2/verifier/pull/47), which stops chains from getting stuck |
| Atoms and molecules with a pseudopotential | 146 | 146 | [#42](https://github.com/jjoshua2/verifier/pull/42) | nothing. A trained iron state passes a pair without warnings. 14 rows include core polarization. **For 13 of them a score and the listed energy cannot be compared**, see below |
| Hydrogen chains in a large basis | 52 | 52 | [#43](https://github.com/jjoshua2/verifier/pull/43) | the largest, 50 atoms in cc-pV5Z, needs 4 to 6 hours on 4 cores for each set of orbitals, once. A 30-atom pair passes |

**Sum:** all 693 rows are accepted by `research-stable` since 2026-12-31 (merge 21538b3: #37 to #43, #45, #47 and #36), and all 50 test files pass on it. Pairs of correlated states are in [trained](trained/README.md). Research evidence, not official.

**What the checks turned up about listed values** (not changed anywhere, for whoever owns the rows):

- `Atom/C_q0_s2_sto3g`, `N_q0_s3_sto3g` and `O_q0_s2_sto3g` hold Hartree-Fock energies of the low-spin state. In the rows' own spin state
  Hartree-Fock gives -37.19839, -53.71901 and -73.80415, and full CI -37.21873, -53.71901 and -73.80415.
- `Molecule/H2O-ge8915f_q0_s0_roosaugdzano` lists -76.0672, below Hartree-Fock in the 41 functions of that set (-76.06384). The triple-zeta
  set of the family gives -76.06689.
- Full CI is exact for the eight STO-3G atoms and ions and is below the listed Hartree-Fock value for B (-24.18926), Be (-14.40366) and C+ (-36.91165).

- **13 rows with core polarization and more than one electron: listed energies and scores cannot be compared.** The source of the listed values displays
  the term without the part that couples electrons, and the research verifier uses the whole term, which lies higher. They are two Hamiltonians, so a
  gap or a record there means nothing. The rows are `_ecepp` of B, Be, C, N, O, F, LiH, BeH2, BH3, CH4, NH3, H2O and HF. The one-electron row, Li, is not affected.
- **13 eCEPP CPP-on labels warrant convention review**: for `Atom/Be_q0_s0_none_ecepp`, the listed -1.01315 is about 1.1 millihartree below an exploratory full-field extrapolation, and close to the one-body-only result. The published displayed operators differ, but current rigorous bounds cannot exclude the listed energy. No reference value is proven wrong. See [independent convention audit](few-electrons/ecepp-convention-review.md) and the unchanged [few-electron numerical table](few-electrons/README.md).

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
