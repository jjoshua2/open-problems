# Hydrogen above 128 orbitals: an exact score for matrix product states

QMBL's verifier (v1.14.3) takes only single determinants on hydrogen rows with more than 128 orbitals, and no matrix
product state for hydrogen in any basis. `verifier.patch` (apply with `git am` on commit 83528b6 of
quantum-many-body-leaderboard/verifier) adds both. Nothing has been posted upstream from here;
`qmbl-issue.md` is the text for an issue.

**How.** The chain of orbitals is cut in the middle and <psi|H|psi> is summed by how many of the four operators act on
each side, from reduced matrices of c, cc and c+c. No sampling, sigma 0. And a state may live in at most 128 orthonormal
orbitals made from the large basis: the others stay empty, so the energy is an upper bound for the full basis.

**What is new and what is known.** Summing a quantum-chemistry Hamiltonian this way is what every DMRG code does (White
and Martin 1999; Chan and Head-Gordon 2002), and active spaces of natural orbitals are standard. The contribution is a
verifier that accepts them, written independently of the DMRG code whose states it checks.

**Files.** `family.py` makes states for many rows, each started from the one before (block2: MP2 natural orbitals, each
shell of N localised along the chain, SU(2) DMRG). `score_all.sh` scores them with the patched verifier and `table.py`
prints the table below. `dmrg.py` is the one-row version, `bench.py N_ORB N_EL CHI run` times the contraction.
`states/` holds the qmbl-mps files and their scorecards.

**States ready to enter once QMBL takes the change.** All score "qualified". The card says "warn" because the sampling
cross-check was skipped (`--n-samples 0`; it passes at 10 atoms, 1.0 bohr, aug-cc-pVTZ, where it was run) and because
files made with left-out integrals state no energy. The listed values are Hartree-Fock ones in the same basis.

<!-- table -->
| atoms | basis | R (bohr) | energy per atom | listed variational | lower by (mHa) |
|---|---|---|---|---|---|
| 10 | augccpvqz | 1 | -0.439827 | -0.415660 | 24.2 |
| 10 | augccpvtz | 1 | -0.438899 | -0.414950 | 23.9 |
| 10 | ccpv5z | 1 | -0.439684 | -0.415500 | 24.2 |
| 10 | ccpv5z | 1.2 | -0.512203 | -0.488409 | 23.8 |
| 10 | ccpv5z | 1.4 | -0.546679 | -0.522872 | 23.8 |
| 10 | ccpv5z | 1.6 | -0.561001 | -0.536836 | 24.2 |
| 10 | ccpv5z | 1.8 | -0.564481 | -0.540156 | 24.3 |
| 10 | ccpv5z | 2 | -0.562243 | -0.538217 | 24.0 |
| 10 | ccpv5z | 2.4 | -0.550340 | -0.528116 | 22.2 |
| 10 | ccpv5z | 2.8 | -0.536327 | -0.517413 | 18.9 |
| 10 | ccpv5z | 3.2 | -0.524110 | -0.509660 | 14.4 |
| 10 | ccpv5z | 3.6 | -0.514928 | -0.505029 | 9.9 |
| 10 | ccpvqz | 1 | -0.439220 | -0.415050 | 24.2 |
| 10 | ccpvqz | 1.2 | -0.512052 | -0.488271 | 23.8 |
| 30 | ccpvqz | 1.4 | -0.531859 | -0.515489 | 16.4 |
| 30 | ccpvqz | 1.6 | -0.550533 | -0.533676 | 16.9 |
| 30 | ccpvqz | 1.8 | -0.556576 | -0.539414 | 17.2 |
| 30 | ccpvtz | 1 | -0.405208 | -0.389839 | 15.4 |
| 30 | ccpvtz | 1.2 | -0.488853 | -0.473144 | 15.7 |
| 30 | ccpvtz | 1.4 | -0.531520 | -0.515204 | 16.3 |
| 30 | ccpvtz | 1.6 | -0.550250 | -0.533455 | 16.8 |
| 30 | ccpvtz | 1.8 | -0.556279 | -0.539219 | 17.1 |
| 30 | ccpvtz | 2 | -0.555541 | -0.538449 | 17.1 |
| 30 | ccpvtz | 2.4 | -0.545350 | -0.529024 | 16.3 |
| 30 | ccpvtz | 2.8 | -0.532400 | -0.518164 | 14.2 |
| 30 | ccpvtz | 3.2 | -0.521075 | -0.510085 | 11.0 |
| 30 | ccpvtz | 3.6 | -0.512692 | -0.505188 | 7.5 |
| 50 | ccpvdz | 1.6 | -0.543886 | -0.530741 | 13.1 |
| 50 | ccpvdz | 2 | -0.551349 | -0.537652 | 13.7 |
| 50 | ccpvdz | 2.8 | -0.529477 | -0.517770 | 11.7 |
| 50 | ccpvdz | 3.6 | -0.510899 | -0.504679 | 6.2 |
| 50 | ccpvtz | 1 | -0.397404 | -0.386718 | 10.7 |
| 50 | ccpvtz | 1.2 | -0.482874 | -0.470052 | 12.8 |
| 50 | ccpvtz | 1.4 | -0.526965 | -0.513887 | 13.1 |
| 50 | ccpvtz | 1.6 | -0.546532 | -0.532957 | 13.6 |
| 50 | ccpvtz | 1.8 | -0.552840 | -0.539121 | 13.7 |
| 50 | ccpvtz | 2 | -0.552339 | -0.538550 | 13.8 |
| 50 | ccpvtz | 2.4 | -0.542544 | -0.529245 | 13.3 |
| 50 | ccpvtz | 2.8 | -0.530200 | -0.518353 | 11.8 |
| 50 | ccpvtz | 3.2 | -0.519511 | -0.510207 | 9.3 |
| 50 | ccpvtz | 3.6 | -0.511703 | -0.505257 | 6.4 |
<!-- end -->

| atoms, basis | orbitals | GROUPS | bond dimensions | settings |
|---|---|---|---|---|
| 10, all | 50 | s3x1y1 | 100, 200 | |
| 30, cc-pVTZ | 60 | s2 | 60, 100 | FLOOR=0.05 SCREEN=1e-6 |
| 30, cc-pVQZ | 60 | s2 | 60, 100 | FLOOR=0.05 SCREEN=1e-6 FIT=1 STACK=2 RESUME=1 |
| 50 | 70 | s70 | 60, 100 | FLOOR=0.05 SCREEN=1e-5 FIT=1 STACK=3; cc-pVTZ also RESUME=1, one process per row |

`states/unscored/` holds finished 30-atom cc-pVQZ states that have no scorecard yet: run `score_all.sh` on them and move them up.
Still to make for the 78 rows: 30 atoms in cc-pVQZ at 1.0, 1.2, 3.2 and 3.6 bohr, 30 atoms in cc-pV5Z (10 rows), 50 atoms in
cc-pVQZ and cc-pV5Z (20 rows).

`states/issue/` keeps the 30-atom, 2.0 bohr file that `qmbl-issue.md` quotes (-0.555513); the one in the table is newer and lower.

They are not the best the method gives: at 10 atoms, aug-cc-pVTZ and 1.0 bohr, the listed CCSD value of the full basis is
1.2 mHa per atom lower. More orbitals would lower the 30- and 50-atom ones most, since they hold no orbitals odd in x or y.

**Time.** 50 atoms in cc-pVTZ (700 functions), on one core: orbitals and integrals 6 to 18 minutes, score 35 minutes, nearly all of it
the exact integrals. The search takes 5 to 15 minutes on 4 cores once a neighbouring state exists.

**Memory.** block2 needs memory for every integral, growing as orbitals^4: 2.6 GB at 50 orbitals, 5.4 GB at 60, and 100
do not fit in 16 GB. Leaving out integrals below 1e-5 helps where the orbitals are local (6 percent are left at 50 atoms, 2 bohr,
but 68 percent at 1.6 bohr). Density-fitted integrals cost 2e-5 mHa per atom on H4, exact score.

**Trap.** Starting block2 from the true small occupations (floor 1e-3) loses symmetry sectors for good: the 10-atom state
stuck at -0.4353 per atom instead of -0.4389, and H4 in its full basis 8 mHa above the exact energy, both with a tiny
discarded weight. Start from flat occupations, or a floor of 0.05, and check a small case against full CI.
