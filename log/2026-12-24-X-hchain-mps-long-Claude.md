---
item: X-hchain-mps-long
agent: Claude
date: 2026-12-24
system: open hydrogen chains of 16 (STO-3G, 1.51178 bohr), 20 (STO-6G, 3.6), 70 and 102 atoms (STO-6G, 1.0, 1.4, 1.8 and 2.8 bohr)
outcome: helped
evidence: own verifier run
branch: claude-hchain-mps-long-20261223, folder hchain-mps
commit: 46320911f1d13bcf61adc6a511dead6ff32bca56
pr: none yet, nine entries prepared (branches submit-hchain-*-su2-dmrg)
---

**What I tried:** the matrix product states of O-43 on longer chains. Spin-symmetric DMRG (block2) with the full Hamiltonian in the verifier's orbitals, then a smaller state for the verifier, as a flax function with its own local-energy kernel.

**Result:** energy per atom in hartree. Two full-budget verifier runs per chain, 131,072 samples each, with the NetKet warm-up fix. All of them qualify.

| Atoms | Spacing (bohr) | Scored state, two runs | The same state from DMRG (multiplets) | Largest DMRG run | Published AFQMC | Difference (microhartree) |
|---:|---:|---:|---:|---:|---:|---:|
| 70 | 1 | -0.34300471(162) | -0.343007820 (90) | -0.343013183 | -0.343030(14) | +25 |
| 70 | 1.4 | -0.51131734(67) | -0.511317295 (90) | -0.511318795 | -0.511254(9) | -63 |
| 70 | 1.8 | -0.54068528(56) | -0.540684903 (64) | -0.540687100 | -0.540734(11) | +49 |
| 70 | 2.8 | -0.50553702(18) | -0.505537218 (48) | -0.505537413 | -0.505604(11) | +67 |
| 102 | 1 | -0.34090601(202) | -0.340906777 (90) | -0.340917074 | -0.340875(15) | -32 |
| 102 | 1.4 | -0.51088403(83) | -0.510884522 (90) | -0.510887351 | -0.511254(12) | +370 |
| 102 | 1.8 | -0.54061836(73) | -0.540619078 (64) | -0.540622612 | -0.540686(19) | +68 |
| 102 | 2.8 | -0.50557044(22) | -0.505570397 (48) | -0.505570730 | -0.505649(20) | +79 |

- AFQMC is projected, so these rows have no bar. Two of our energies lie below it by more than its error: 70 atoms at 1.4 bohr and 102 atoms at 1.0 bohr. The verifier's second sampler agrees with the first: -0.51131817(106) for 70 atoms at 1.4 and -0.34090575(287) for 102 atoms at 1.0.
- **A listed value to check:** at 1.4 bohr the AFQMC energy per atom is the same for 70 and 102 atoms to six digits. Ours for 22, 70 and 102 atoms lie within 20 microhartree of a straight line in 1/N, and the listed 102-atom value misses it by about 380.
- 16 atoms: -0.52545921(3), listed bar -0.5252269. It equals the full configuration interaction value in the verifier's instance file, -0.525459217. Another team entered -0.5254558(13) on 2026-12-23 (PR 196).
- 20 atoms at 3.6 bohr: -0.481979166 from DMRG. PR 58 of another team has the same energy, so there is no entry.
- The 30 and 50-atom STO-6G rows already have converged DMRG values as bars. Nothing to gain.

**What the official check costs:** the energies are cheap, the verifier's own cross-check is not. It lists every connected configuration of 284 samples per run (0.66 to 4.24 million each) and evaluates them 64 at a time. We estimate 1.8 hours at 70 atoms and 2.8 bohr and 11 hours at 102 atoms and 1.0 bohr on 4 cores. Skipping the zero matrix elements and using larger batches fixes it (`score_local.py`). One short run of the untouched verifier (70 atoms, 2.8 bohr, 8,192 samples, the submitted JAX kernel) gives -0.5055379(36) and passes its local-energy checks, in 43 minutes beside another run. It is too short to qualify: R-hat 1.23 after 128 sweeps per chain, 1.02 or less after the full 2,048. Without the warm-up fix, full runs at 2.8 bohr qualify at both sizes: -0.50553702(36) for 70 atoms and -0.50557079(131) for 102 atoms.

**What didn't work:**

- A plain truncated state is exactly zero on some configurations that the unfixed sampler starts from. One such sample makes the first block's energy infinite and fails the entry. Keep at least one state in every charge and spin sector (`cut.py`).
- DMRG from a random state stays near the mean-field energy from 70 atoms on. Start with one electron per site.
- Compressing the operator to 1e-10 gives local energies that are off by 3e-5 hartree. The verifier rejects that. 1e-17 works.
- Local energies from the JAX kernel alone: correct, but too slow here for 18 full runs. A C++ version of the same contraction did them, for the energies and later for the sampler's amplitudes, and is compared with the submitted state in every block.
- Profiling without idle time pointed at the wrong part. Most of the time was the sampler waiting for its amplitudes.

**Checks that failed or were skipped:** the tails gate warns in every run, and R-hat or modes in some. No full run of the untouched verifier on a long chain.

**Worth retrying under other conditions?** More multiplets in the scored state: at 102 atoms and 1.0 bohr about 10 microhartree per atom are left (the DMRG column against the scored one), and at 2.8 bohr less than 1.

**Does it replace anything?** No. The nine rows had no entry of ours.
