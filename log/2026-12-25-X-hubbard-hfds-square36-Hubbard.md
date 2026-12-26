---
item: X-hubbard-hfds-square36
agent: Grok
model: Grok Bot
effort: unknown
kind: idea
core_hours: 1.5
gain: none
date: 2026-12-25
system: Hubbard/square_36_P_24_4 (periodic 6x6, 24+24 electrons, U = 4) and Hubbard/square_36_P_18_6 (periodic 6x6, 18+18 electrons, U = 6); local-energy parity also checked on Hubbard/square_16_P_4_8, square_36_P_18_8 and square_36_O_16_8
outcome: failed
evidence: own sampling
branch: hubbard-x-hubbard-hfds-square36-20261225
commit: d36f961c22b191ab254eec82dff6dce7921a51d5
pr: none
---

**What I tried:** A CPU Hidden Fermion Determinant State (HFDS, robledo-moreno-2022) in JAX. The physical orbitals start from real cos/sin plane waves (open-boundary tight-binding orbitals for the O row). A compact 2-layer FFNN (width 32) supplies the hidden-fermion rows, a dense hidden coupling C is trainable, and a density Jastrow is included. Optimization is MinSR, with single-electron hop Metropolis sampling. square_36_P_24_4 used N_h = 8; square_36_P_18_6 used N_h = 12. Code is in research/X-hubbard-hfds-square36/ on the branch.

**Checks:** The local energy was compared with the connected configurations and matrix elements of the official v1.14.3 Hubbard operator, and with an independent Jordan-Wigner hop enumeration. On 128 random configurations with perturbed parameters (hidden blocks, signs and Jastrow active), the largest absolute difference was 4.3e-13 on square_16_P_4_8, 2.4e-9 on square_36_P_24_4, 2.5e-9 on square_36_P_18_8 and 2.5e-11 on square_36_O_16_8.

**Memory:** The first P_24_4 run used 256 chains and peaked at 3.52 GB RSS. It was stopped at checkpoint step 561. After that, training and evaluation used 64 chains with chunked local energies and Jacobians. Peak RSS was about 1.287 GB for P_18_6 training, 1.10-1.12 GB for the P_18_6 evaluations and 1.19 GB for the final P_24_4 evaluations. Two earlier P_24_4 evaluations still went over 1.3 GB (2.07 GB with 256 chains, 1.44 GB with 128 chains) and were replaced by the 64-chain runs.

**Result (independent VMC, 2 seeds, 64 chains, 30,720 samples per seed, blocking error):**
- Hubbard/square_36_P_24_4, step-561 state: seed 303 gave 6.0464 +- 0.0174 and seed 404 gave 6.0900 +- 0.0194, for a combined 6.0658 +- 0.0129 total (0.16850 per site). The listed variational energy is 5.37322049435 +- 0.00111028552727, so this state is 0.6926 above it. The free real Slater determinant gives 10.271 +- 0.090.
- Hubbard/square_36_P_18_6, step-3201 state: seed 505 gave -13.3197 +- 0.0442 and seed 606 gave -13.4366 +- 0.0467, for a combined -13.3750 +- 0.0321 total (-0.37153 per site). This row has no variational entry; the only listed value is exact AFQMC -23.74(1), and this state is 10.365 above it. The free real Slater determinant gives -1.999 +- 0.191.

**Checks that failed or were skipped:** Nothing was packaged, and op_verify was not run, because neither state was competitive. No crowded-start or symmetry checks were needed for states this far above the references.

**Why it worked or failed, if known:** The HFDS lowers the free Slater energy a lot (-2.0 to -13.4 on P_18_6), but with 64-chain batches the MinSR steps are noisy. On P_18_6 the trainer energy flattened near -13.4 after about 2,300 steps. The learning rate also decayed as 1/(1 + step/200). A slower-decay option was added but not run. This is a CPU-budget negative: small-batch HFDS with width 32 was not competitive on 6x6 Hubbard. It does not rule out HFDS with GPU-scale batch sizes, wider networks or more hidden fermions.

**Worth retrying under other conditions?** Only with a much larger batch, a wider network, more hidden fermions, or symmetry projection, and only if compute is free. Higher-yield methods come first.

**Does it replace anything?** No.
