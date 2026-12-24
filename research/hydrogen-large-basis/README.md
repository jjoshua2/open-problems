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

**Files.** `dmrg.py` makes a state with block2 (RHF, MP2 natural orbitals, each shell of N localised along the chain,
SU(2) DMRG) and writes the qmbl-mps file. `bench.py N_ORB N_EL CHI run` times the contraction on random states.
`states/` holds scored files and their scorecards.

**States.** Natural orbitals per atom: `s3x1y1` (10 atoms, 1.0 bohr, D 100 then 200, no `FLOOR`) and `s2` (30 atoms, 2.0 bohr, D 60
then 120, `FLOOR=0.05`). They are small demonstration states, not the best the method gives: at 10 atoms, the listed CCSD value
of the full basis is 1.2 mHa per atom lower.

**Trap.** Starting block2 from the true small occupations (floor 1e-3) loses symmetry sectors for good: the 10-atom state
stuck at -0.4353 per atom instead of -0.4389, and H4 in its full basis 8 mHa above the exact energy, both with a tiny
discarded weight. Start from flat occupations, or a floor of 0.05, and check a small case against full CI.
