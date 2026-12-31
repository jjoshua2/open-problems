# Floors for hydrogen chains in small basis sets

Proved lower bounds on the ground-state energy of open chains of N protons at spacing R (bohr) with N electrons, in STO-6G and STO-3G. Energies in hartree per atom, nuclear repulsion included.
The Hamiltonian is the benchmark's (`qrec_verify/chem.py`): E_nuc + sum h_pq c'_ps c_qs + 1/2 sum (pq|rs) c'_ps c'_rt c_st c_qs in the orthogonalised atomic orbitals. Its lowest energy is the full CI energy of the basis, not the
energy of real hydrogen. The registry had weak floors (14% to 39% below the best energies, made by another agent of the project) for 15 of the 16 cells. `floors.csv` has the same numbers.

16 cells:

| Cell | Floor per atom | Best energy per atom | Gap | Floor, total | Triples |
|---|---:|---:|---:|---:|---|
| Hchain/chain_16_O_R1.51178_sto3g | -0.5269329 | -0.5254592 | 0.28% | -8.43093 | [4, 7] |
| Hchain/chain_20_O_R3.6_sto6g | -0.4830109 | -0.4819792 | 0.21% | -9.66022 | [4, 7] |
| Hchain/chain_22_O_R1_sto6g | -0.3592364 | -0.3575080 | 0.48% | -7.90320 | [4, 7] |
| Hchain/chain_22_O_R1.4_sto6g | -0.5162690 | -0.5144570 | 0.35% | -11.35792 | [4, 7] |
| Hchain/chain_22_O_R1.8_sto6g | -0.5434135 | -0.5412071 | 0.41% | -11.95510 | [4, 7] |
| Hchain/chain_22_O_R2.8_sto6g | -0.5081996 | -0.5053251 | 0.57% | -11.18039 | [4, 7] |
| Hchain/chain_30_O_R1_sto6g | -0.3540005 | -0.3518877 | 0.60% | -10.62002 | [4, 7] |
| Hchain/chain_30_O_R1.2_sto6g | -0.4646531 | -0.4618050 | 0.62% | -13.93960 | [4, 7] |
| Hchain/chain_30_O_R1.4_sto6g | -0.5162060 | -0.5132063 | 0.58% | -15.48618 | [4, 7] |
| Hchain/chain_30_O_R1.6_sto6g | -0.5379768 | -0.5349780 | 0.56% | -16.13931 | [4, 7] |
| Hchain/chain_30_O_R1.8_sto6g | -0.5441950 | -0.5409897 | 0.59% | -16.32585 | [4, 7] |
| Hchain/chain_30_O_R2_sto6g | -0.5422313 | -0.5385523 | 0.68% | -16.26694 | [4, 7] |
| Hchain/chain_30_O_R2.4_sto6g | -0.5265841 | -0.5231183 | 0.66% | -15.79753 | [4, 7] |
| Hchain/chain_30_O_R2.8_sto6g | -0.5090180 | -0.5054037 | 0.72% | -15.27054 | [4, 7] |
| Hchain/chain_30_O_R3.2_sto6g | -0.4943715 | -0.4913033 | 0.62% | -14.83115 | [4, 7] |
| Hchain/chain_30_O_R3.6_sto6g | -0.4836202 | -0.4820203 | 0.33% | -14.50861 | [4, 7] |

"Best" is the lowest energy in our table of the benchmark (`best.csv`; published values or our own density-matrix renormalisation, both from above). The gap is (best - floor) / |best|.
The floors hold for all states with N electrons, of any spin, not only for S_z = 0.

## Proof

Write E_pq = sum_s c'_ps c_qs, e_pqrs = sum_st c'_ps c'_rt c_st c_qs. For any positive matrices Z_s, Z_t, G, F, X, Y (names below) `proof.py` rewrites the Hamiltonian as

    H = sum Z_s S S' + sum Z_t T T' + sum G E' E / 2 + sum F V' V / 2 + sum X (A' A + A A') + sum Y (B' B + B B')
        + const + sum g_pq E_pq + sum k[pq|rs] e_pqrs

1. **Operators.** S, T: singlet and triplet pairs c c of two orbitals (holes: S S'). E: one electron moved; V its three spin components. A: every c_a and sum_s c'_as c_bs c_c for chosen triples (spin 1/2).
   B: the spin-3/2 operators c' c c of triples. In A' A + A A' the products of six operators cancel, so everything on the right has at most two electrons.
   The sums run over the three components of T and V; for A and B the mean over their two or four components is meant. H does not change under spin rotations, so the state may also be replaced by its average over them; then one component of A and B is enough.
2. **Signs.** Each sum with a positive matrix is >= 0 in every state.
3. **The rest is a two-body operator.** With N electrons sum_r e_pqrr = (N - 1) E_pq, which turns the one-body part into a two-body part: const + sum k'[pq|rs] e_pqrs.
   Written with normalised pairs this is sum K c' c' c c. The density matrix of the pairs is positive and has the trace N (N - 1) / 2. Hence

       E_0 >= const + N (N - 1) / 2 * (least eigenvalue of K on singlet and on triplet pairs).

4. **Nothing else is assumed**: no singlet, no mirror symmetry, no size of any moment. The mirror only halves the matrices in the search. Any matrices in the file give a valid floor, only the quality depends on the search.
5. **Rounding.** Every matrix from the file is lifted by a multiple of the unit matrix until a floating-point Cholesky factor proves it positive (Rump's criterion). For every coefficient the program counts the terms and adds up their sizes;
   the rounding error is at most 1.01 n 2^-53 times that sum. The least eigenvalue is proved by the same Cholesky test, and the floor is rounded down. This is double precision with an error bound, not exact arithmetic.
6. **Integrals.** The benchmark defines its integrals as pyscf's double-precision numbers. If E_nuc, every h_pq and every (pq|rs) change by at most d, the energy changes by at most d (1 + N r + N (N - 1) r (r + 1) / 2) for r orbitals.
   The floors are lowered by this amount for d = 1e-11 (1.2e-6 in total for 22 atoms, 4.1e-6 for 30). That covers integrals below 1e-12, which the benchmark's operator drops, and pyscf's own screening: against a transformation without screening
   the largest difference was 1.2e-12 (30 atoms, R = 1) and below 1e-13 for R >= 1.5. That the exact integrals of the basis lie within 1e-11 is not proved.

**Triples.** [4, 7] in the table: all triples (a, b, c) within 4 neighbouring orbitals, and those with b = a or c = a (an electron removed, dressed by the density or the spin at a) within 7. [4, 4]: only the first kind.

What each set of conditions brings:

| | 22 atoms, R = 1.4 | 22 atoms, R = 1.8 | 10 atoms, R = 1.8 (exact -5.42439) |
|---|---:|---:|---:|
| pairs, holes, particle-hole | -11.36744 (0.44%) | -11.98005 (0.62%) | -5.44742 (0.42%) |
| and triples [4, 4] | -11.36183 (0.39%) | -11.96985 (0.53%) | -5.44058 (0.30%) |
| and triples [4, 7] | -11.35792 (0.35%) | -11.95510 (0.41%) | -5.43475 (0.19%) |

Other sets on 10 atoms: dressed operators alone -5.44566; triples in 3 and dressed ones in 7 orbitals -5.43858; dressed ones at every distance -5.43501 (same as 7); one more kind, triples with two neighbours and the third up to 6 away, -5.43454.

## Files and replay

    python3 replay.py                      # proves all floors and writes floors.csv; no optimiser; 30 s on one core, 0.4 GB
    python3 replay.py chain_22_O_R1.8_sto6g
    python3 check_identity.py              # the identity of the proof on explicit states, 2 to 6 orbitals (4 s)
    python3 check_certificate.py chain_30_O_R1.8_sto6g       # the same for a stored certificate on a random state (3 s)
    python3 check_small.py                 # exact energies, tables of the search, floors of 4, 6, 8 atoms (1 minute)
    python3 certify.py chain_22_O_R1.8_sto6g '[4, 7]' '[[0.3, 200], [0.1, 150]]' 40        # search again (2 minutes)

- `algebra.py`: products of fermion operators, exact fractions. `model.py`: integrals (pyscf), moments and tables for the search. `solve.py`, `positive.cpp`: Douglas-Rachford iteration with Anderson acceleration.
- `proof.py`: the floor from given matrices, with bounds for all rounding errors. It does not use the tables of `model.py`.
- `certificates/`: the positive matrices, even and odd under the mirror, lower triangles in single precision with 19 binary digits (0.5 MB for 16 atoms, 1.3 MB for 22, 3.2 MB for 30). Matrices for pairs are not stored: step 3 finds the best ones.
- One search needs up to 1.5 GB and 1 to 3 minutes on one core (0.2 s per step for 22 atoms, 0.4 s for 30). The search of a long chain starts from the matrices of a shorter one (`spread` in certify.py): 60 steps then do more than 400 from nothing (30 atoms, R = 3.6 from 20 atoms).
  `build/` keeps the states of the searches on this machine only.

## Checks

- `check_identity.py`: 2 to 6 orbitals, all electron numbers from 2 on, random integrals, random positive matrices, random states without symmetry: both sides agree to 4e-14 and every state lies above the floor. Two operators of three orbitals have at most six different
  orbitals, so every case of coinciding indices occurs.
- `check_certificate.py`: the stored certificates themselves at full size, on random sums of 20 configurations of different S_z. The operators act bit by bit, without the algebra of the proof. All 16: both sides agree to 4e-13.
- `check_small.py`: H10 at R = 1.8 in STO-6G has the published full CI energy -5.42438538 with our integrals. The moments of the exact 6-atom state give its energy, satisfy the equalities (6e-15) and make all matrices of the search positive (least eigenvalue -9e-16).
  Floors of 4, 6 and 8 atoms at R = 1, 1.8, 2.8 lie below the exact energy of every spin sector, by 0.004% to 0.26%.
- Our integrals equal those of the benchmark's verifier (largest difference 2e-16, four chains), and the Hartree-Fock energy of H10 from them equals pyscf's own (-5.2701428416).
- Every floor lies below the best energy of its cell (`replay.py` asserts it).

## Where the gap comes from

- **Search stopped early.** The solver's own dual value (not proved) lies 0.16% (R = 3.6) to 0.5% below the best energy, the certificates 0.21% to 0.72%. More steps from the stored states would close most of this difference, most of all for 30 atoms at R = 2 to 3.2,
  where the searches had only 60 to 250 steps after their start from shorter chains.
- **Conditions not complete.** At R = 1.8 the same conditions leave 0.15% on 8 atoms, 0.19% on 10 and about 0.4% on 22 (converged values). Metallic chains (small R) need three-body operators over longer distances; for stretched chains [4, 7] is nearly enough.
  Triples within 6 neighbours would be the next step, at about twice the size of the matrices.

## Did not help

- Other penalties of the solver (8 atoms, pairs only, one penalty throughout): 0.3 was best, 1, 0.1, 0.03 and 3 gave floors 0.001 to 0.04 lower.
- Eigenvectors in single precision: not faster at these sizes.
- Starting from another distance R of the same length: 200 steps were not enough where R changes by more than about 0.4 (30 atoms, R = 3.2 from 2.4: gap 1.07%). Starting from a shorter chain at the same R is much better.
- Certificates with 16 binary digits: floors 0.0005 to 0.003 lower in total.
- 50 atoms and more: about 8 s per step and 4 GB for the equalities as programmed. It needs particle-hole and hole operators limited to near orbitals. Larger bases (cc-pVDZ) were not tried: 5 orbitals per atom, and orbitals that change sign under the mirror are not done yet.

## The referee

A separate agent attacked the proof (`breaker/REPORT.md`): its own expansion in spin orbitals reproduces all 16 floors to 5e-9, the identity holds as an operator equation for 2 to 4 orbitals and on random states for every
stored certificate, and the floors of 4, 6 and 8 atoms stay below full CI. Verdict: sound, after one correction that is made here: the 16-atom cell had been proved for the rounded distance in its name (1.51178),
while the instance has 1.5117808996520496 bohr (0.8 Angstrom). Its remark for later: half of the lift of the matrices is enough, which gains 5e-5 to 6e-4 hartree in total.

## Not checked

- The literature was searched only briefly, see below.
- `best.csv` was copied from the table of the benchmark's best energies and not recomputed.

## Earlier work

- The conditions are standard: pairs, holes and particle-hole (Coleman 1963; Garrod and Percus 1964), three-body T2 (Erdahl 1978; Zhao, Braams, Fukuda, Overton, Percus 2004), and T2 together with single operators (called T2'). Mazziotti and others applied them to hydrogen chains.
- Proved lower bounds with all rounding errors controlled exist for small molecules: Chaykin, Jansson, Keil, Lange, Ohlhus and Rump, "Rigorous lower bounds for the ground state energy of molecules by employing necessary N-representability conditions",
  J. Chem. Theory Comput. 16, 7342 (2020). The idea to repair an approximate dual solution and to bound the rounding errors is theirs as well. We used neither their code nor VSDP, and only read the abstract.
- What may be new here: floors for these 22 and 30 atom chains, three-body operators chosen by distance, and the last step, where the trace of the pair density matrix replaces bounds on single moments.
- The energies of long chains in many methods: Motta et al., Phys. Rev. X 7, 031059 (2017).
