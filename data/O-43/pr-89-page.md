Replaces the four Hartree-Fock determinants in this pull request with matrix product states of the full Hamiltonian. This pull request no longer needs the `det` schema change (#88).

| Row | Energy per atom (hartree), two full verifier runs | Earlier determinant |
|---|---:|---:|
| `chain_22_O_R1_sto6g` | -0.357508017(29) | -0.349806 |
| `chain_22_O_R1.4_sto6g` | -0.514456979(10) | -0.503635 |
| `chain_22_O_R1.8_sto6g` | -0.541207146(5) | -0.525576 |
| `chain_22_O_R2.8_sto6g` | -0.505325074(1) | -0.466647 |

- Spin-symmetric DMRG with 200 multiplets, converged: doubling the bond dimension lowers the energy per atom by less than 1e-9.
- The state is a flax function with an exact local-energy kernel. A full run takes about 45 minutes on one CPU core.
- Please run it with working burn-in: NetKet 3.22.4 skips the burn-in on these rows (verifier issue 2, fix in verifier #4). Our runs include that fix.
- An AI agent wrote the code, ran the calculations and wrote this text, at the request of the account owner.
