# Independent attack on the floors for hydrogen chains (16 cells, STO-3G / STO-6G)

Referee's report, 2026-12-25, 04:18 to 04:45 UTC. Target: `../REPORT.md`, `../floors.csv`. Nothing of the author was changed. `verdict.csv` has the numbers to register.

## Verdict

- **Proof and program: SOUND.** The identity, the averages over spin, the trace step, the N - 1 conversion, the rounding and the allowance for the integrals all hold. All 16 floors were recomputed with an own program.
- **15 cells may be registered** as in `floors.csv` (`verdict.csv` rounds them down once more, to six decimals per atom).
- **Hchain/chain_16_O_R1.51178_sto3g: the claimed number was proved for another Hamiltonian.** The instance file has R = 1.5117808996520496 (0.8 Angstrom); `model.integrals` reads R = 1.51178 from the name.
  The integrals differ by up to 1.5e-5, the allowance covers 1e-11. With the right R the author's own prover gives -8.4309264 = -0.5269329 per atom, which is **below** the claimed -0.5269323. Register -0.526933.
  (The claimed number is true all the same: the same matrices with the smaller lift described below prove -8.4307836.)

## Flaws

1. The spacing of the 16-atom cell, above. The other 15 names carry the exact R; checked against all 16 instance files of the public repository (R, basis, N_up = N_dn = N/2, open chain).
2. The column "Floor, total" in `../REPORT.md` is rounded to the nearest digit, not down. In 6 cells (30 atoms, R = 1, 1.2, 1.6, 2.4, 3.2, 3.6) it is above the proved number, by up to 4e-6. `floors.csv` is right. Do not register from that column.
3. "The first proved floors for these cells that we know of" is not right: the registry already has floors for the 15 STO-6G cells (HC-STO6G-COULOMB, HC-STO6G-DENSE, 14% to 39% below the best energies). These here are far better. Only the 16-atom cell has none.
4. Not an error, but lost accuracy: `proof.lifted` doubles the lift when its first Cholesky test fails, which happens for all six matrices in every cell. The smallest sufficient lift gives floors 5e-5 to 6e-4 hartree higher in total (last column of `verdict.csv`).
5. Not an error: k' in the code is not symmetric (2 X {c', T} is stored for X ({c', T} + h.c.)), so H = squares + rest holds for the Hermitian part. `floor` symmetrises before it takes the eigenvalue. The report does not say so.

## 1. By hand

- **Six-operator products.** With T = c'_a c_b c_c and U = c'_d c_e c_f, {T', U} = d_ad c'_c c'_b c_e c_f + (d_fc d_eb - d_fb d_ec) c'_d c_a - d_fc c'_d c'_b c_e c_a + d_fb c'_d c'_c c_e c_a + d_ec c'_d c'_b c_f c_a - d_eb c'_d c'_c c_f c_a.
  T'U and U T' leave - and + c'_d c'_c c'_b c_e c_f c_a. Only the anticommutation relations are used, so coinciding orbitals make no difference.
- **Singles with triples:** {c'_x, T} = d_cx c'_a c_b - d_bx c'_a c_c; the four-operator products cancel as well.
- **Averages.** H and the state's average over spin rotations are scalars; the average of O' O for one component of a spin-s operator is the mean over its 2 s + 1 components: 1/2 for A, 1/4 for B.
- **One-body part.** sum_k c'_i c'_k c_k c_j = c'_i N c_j = (N - 1) c'_i c_j on N electrons.
- **Trace.** <P'_a P_b> over the pairs i < j of spin orbitals is positive with the trace sum_(i<j) <n_i n_j> = N (N - 1) / 2, an equality. So a positive least eigenvalue would be used correctly too (here all are negative).
- **Allowance.** |one-body part| <= N |dh| <= N r d. On normalised pairs an entry of the two-body part changes by at most 4 * d / 2 = 2 d, the matrix has at most r (r + 1) / 2 rows: N (N - 1) / 2 * r (r + 1) * d. Agrees with `proof.allowance`.
- **Rounding.** Terms counted, sizes added, floor rounded down with `ROUND_FLOOR`: correct. Stored single-precision numbers are converted exactly.

## 2. Own programs

- `own.py`: own expansion in spin orbitals (60 modes for 30 atoms), all components of S, T, E, V, A, B summed explicitly, no reduction to singlets and triplets. From the author only the stored matrices and lists of triples.
- `cellrun.py`: own integrals (all (pq|rs) without screening, own nuclear repulsion), own floor. Positivity is proved from the residual of a Cholesky factor, not by Rump's criterion. All 16 cells (`cells.log`): with the author's lifted matrices
  both floors agree to 5e-9 before the allowance; constant, singlet and all three triplet blocks agree to 1e-15 (`compare.py`, 16 atoms). Every lifted matrix is positive.
- `cell16.py`: the 16-atom cell with both spacings.
- `fock.py`: H - squares - rest = 0 as an equality of matrices on the whole space of N electrons, for 2, 3, 4 orbitals, every N >= 2, every S_z, every triple (a, b, c), random numbers: 4e-14. One entry of k' changed by 1e-3 gives 1e-3 to 2e-3.
- `states.py`: all 16 stored certificates at full size on two random states each (14 configurations near the alternating one, 14 far from it; S_z from -3 to 3), <H> from the Slater-Condon rules, squares by acting on bit strings: 
  both sides agree to 3.4e-13 in all 16 cells, the trace of the pair matrix is N (N - 1) / 2, every square is >= 0 (`states_all.log`).
  Changes by hand are seen: one k' + 1e-6 gives 2e-6, 1/3 instead of 1/4 for B gives 0.03 to 0.6.
- `small.py`: with two electrons and no matrices the floor equals the exact energy to 1e-9, singlet and triplet, two chains. That fixes N (N - 1) / 2, N - 1 and the pairs p = q. Chains of 4, 6, 8 atoms at R = 1, 1.8, 3.6: own floors lie 1.4e-5 to 6e-3 below the exact energies of all S_z, never above.
- `factors.py`: with only one component of A and B the rest is not a scalar (up-up and down-down differ by 0.25); its average over rotations equals the rest with 1/2 and 1/4 to 4e-16. Allowance for d = 1e-6: bound 0.117, worst direction found 0.059.

## 3. The Hamiltonian and the energies

- `instance.py` runs the verifier's own `chem.py` (github.com/quantum-many-body-leaderboard/verifier, commit 83528b6) on the instance files: the author's integrals agree to 2e-16 in 15 cells and differ by 1.5e-5 in the 16-atom cell. Unscreened integrals differ by at most 1.2e-12 (30 atoms, R = 1).
- Unrestricted Hartree-Fock on these Hamiltonians equals the published HF rows of all ten 30-atom cells to the last printed digit (basis, bohr, nuclear repulsion, totals).
- `gauss.py`: the integrals from the closed formulas for s functions (Boys function), without pyscf, for the 16-atom cell, 22 atoms at R = 1.8, 30 atoms at R = 1 and 3.6: they agree with pyscf's to 7e-13 if pyscf's
  exponents and coefficients (8 to 10 digits) are used. So the allowance of 1e-11 is ample, though this is a computation in double precision, not a proof. With the 10-digit tables of the Basis Set Exchange the integrals move by 4e-11 (STO-6G) and 4e-9 (STO-3G):
  the floors belong to pyscf's constants, which is how the benchmark defines the basis.
- The benchmark's rows are totals; the comparison table is per atom. `floors.csv` has both, consistently.
- Every floor lies below every published energy of its cell, also below the methods that are no bounds (coupled cluster, embedding), by 0.02 to 0.10 hartree. The 16-atom cell has a published exact energy, -8.4073475.

## Not tested

- NetKet's operator itself (it transforms the integrals on its own and drops those below 1e-12): not installed here, covered only by the allowance of 1e-11.
- A proof that pyscf's numbers equal the exact integrals of the basis to 1e-11 (only the comparison above, four cells). The floors are for the Hamiltonian with pyscf's numbers, as the author says.
- The verifier pins pyscf 2.15.0, installed here is 2.15.1.
- The best energies of the 20 and 22 atom cells beyond the published rows (own density-matrix renormalisation of the project).
- The search (`certify.py`, `solve.py`) was not reviewed: it only proposes matrices.

## Replay

The author's `replay.py` from a clean copy (programs, certificates, `best.csv`): 32 s, `floors.csv` identical.

    python3 cellrun.py chain_22_O_R1.8_sto6g      # 6 s; 30 atoms 15 to 35 s
    python3 cell16.py; python3 fock.py; python3 states.py chain_30_O_R1_sto6g; python3 factors.py; python3 compare.py; python3 instance.py; python3 gauss.py; python3 verdict.py
    python3 small.py                              # needs a copy of the author's programs in /tmp/hcref

`instance.py`, `cell16.py` read the clone in /tmp/refqmb/verifier.
