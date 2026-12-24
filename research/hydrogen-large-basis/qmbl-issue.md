**Title:** Hydrogen above 128 orbitals: score matrix product states exactly, in a state's own orbitals (working code)

**What happens now.** 122 open hydrogen rows have more than 128 orbitals. The verifier takes only single determinants there (`det:`), and refuses MPS files for hydrogen in any basis, because an MPO of the full two-electron Hamiltonian has a bond dimension of order n_orb². In 78 of the 122 rows the best variational energy is a mean-field one, 8 to 28 mHa per atom above the best estimates.

**Two additions, which work together.**

1. *`mps-score` for hydrogen in a Gaussian basis, without an MPO.* The chain of orbitals is cut in the middle and `<psi|H|psi>` is summed by how many of the four operators act left of the cut. The cost is about 5 n³χ³/3 operations and n²χ²/2 numbers, before the particle numbers reduce both. There is no sampling, so sigma is 0.
2. *A state may bring its own orbitals.* The file gets an optional dataset `orbitals` (n_ao x m, m ≤ 128, orthonormal combinations of the basis functions). A state in m orbitals with the others empty is a state of the instance's own Hilbert space, so its energy is an upper bound whatever the orbitals are. The verifier computes all integrals itself. The same works for sampled states with `score --orbitals FILE.npz`.

**Code.** A patch of three commits on v1.14.3 (83528b6), to apply with `git am`: https://raw.githubusercontent.com/jjoshua2/open-problems/claude/project-thread-blav48/research/hydrogen-large-basis/verifier.patch

- `qrec_verify/mps_chem.py` (new): the contraction, the gates, a sampling cross-check with NetKet's operator.
- `qrec_verify/chem.py`, `mps.py`, `op_verify.py`: the orbitals and the routing. Other models take the same path as before.
- `adapters/mps_block2.py` (new): writes the file from block2, SU(2) or SZ.
- `MPS_FORMAT.md`, `README.md`, `DESIGN.md`, and tests in `tests/test_mps.py`.

**Checks.**

| check | result |
|---|---|
| random states and integrals, 4 and 5 orbitals, every cut, against the sum over all orbital quadruples | 5e-14 |
| random states on H4, own orbitals and Loewdin orbitals, against NetKet's operator | 1e-10 |
| H4 cc-pVDZ, block2 DMRG | block2's energy to 2e-14; 1e-9 Ha above pyscf's FCI |
| RHF determinant of H10 cc-pVTZ (140 orbitals) written as an MPS | pyscf's RHF energy to 1e-8 |
| hydrogen routes that already worked (dense and factorised integrals, NetKet operator, determinant kernel), old code against new | identical to the last bit |
| non-orthonormal orbitals, wrong sizes, mixed particle numbers, wrong stated energy | refused or failed |

**Two real rows**, with block2 states in natural orbitals. Every gate passes, except that the sampling cross-check is skipped with a warning for 30 atoms.

| row | orbitals of the basis | used by the state | bond dimension | energy per atom | listed variational |
|---|---|---|---|---|---|
| `Hchain/chain_10_O_R1_augccpvtz` | 230 | 50 | 428 | **-0.438899** | -0.41495 (HF) |
| `Hchain/chain_30_O_R2_ccpvtz` | 420 | 60 | 263 | **-0.555513** | -0.53845 (HF) |

The files are 7 MB each and are in `states/` beside the patch, with their scorecards.

**Time on 4 CPU cores**, for one contraction (the gate below roughly doubles it):

| orbitals | electrons | bond dimension | time | memory |
|---|---|---|---|---|
| 120 | 30 | 300 | 2.3 min | 1.1 GB plus 3.3 GB of integrals |
| 120 | 30 | 600 | 9 min | 4.3 GB plus 3.3 GB of integrals |

These two are random states with realistic charge sectors. The estimate for bond dimension 1,000 is 65 Tflop against 14 for 600, so about 45 minutes on the same cores. No GPU is needed.

**New gate.** `second cut`: the energy is summed again with the chain cut at N/3 instead of N/2, which moves terms between all parts of the sum. The two must agree to 1e-9 relative. The sampling cross-check is limited to 80 orbitals and is skipped with a warning above that, so there the second cut is the main safeguard.

**What was not tested.** `nk_chem_large` and the largest chains of `nk_chem` need more than the 16 GB of our machine; `nk_chem_large` stops at the same allocation with the unchanged v1.14.3. Real states above 60 orbitals, sheets, and a GPU. The code is numpy only. There is no variance (`<H²>`) for hydrogen, so those cards carry no V-score.
