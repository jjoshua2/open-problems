# Hydrogen-chain DMRG on Hchain/chain_70_O_R2.8_sto6g

A matrix product state for the open chain of 70 hydrogen atoms at 2.8 bohr in the STO-6G basis, in the verifier's Loewdin orbitals.
Two-site DMRG in block2 with SU(2) spin symmetry optimised it for the full Hamiltonian. It keeps 48 spin multiplets, plus at least one
state in every charge and spin sector, so that no configuration a random start visits has an amplitude of exactly zero. The state is then
written in the S^z basis, which changes nothing in it.

| | energy per atom (hartree) |
|---|---|
| this state, two verifier measurements | -0.50553702(18) |
| this state, from DMRG | -0.505537218 |
| our largest DMRG run (200 multiplets) | -0.505537413 |
| listed, projected (ph-AFQMC, Motta et al. 2017) | -0.505604(11) |

There is no listed variational value on this instance. The listed auxiliary-field Monte Carlo value is 67 microhartree per atom lower. It is projected, so it is not an upper bound.

## Measurement

`op_verify.py score` (qrec_verify v1.14.3), 131,072 samples from each of two seeds, 64 chains: -0.50553699(24) and
-0.50553705(26), 0.2 combined sigma apart. Both qualify. The status is `warn` for: modes, rhat, tails.

Our copy of the verifier (`score_local.py`) differs in these points, none of which changes a formula:

- NetKet 3.22.4 skips the warm-up sweeps; we applied the fix of verifier pull request 4.
- The cross-check with the verifier's own estimator skips matrix elements that are zero and evaluates more amplitudes per call.
- The local energies came from a C++ version of the submitted kernel (`fastkernel.cpp`), which agrees with it to better than 1e-10 hartree.
  The verifier's cross-check covered these values in every block. With seed 2, after the first few samples, it took its amplitude ratios from the same C++ file,
  compared each time with the submitted state on 4,096 of them.
- With seed 3, the sampler took its amplitudes from that C++ file too, compared with the submitted state on 4,096 configurations for every checked sample.
  A test at 70 atoms (16,384 samples, one seed) gave exactly the same energies either way.

**Cost of an unmodified measurement:** the kernel is cheap, but the cross-check evaluates about 284 samples times 663,741 connected
configurations, 64 at a time. That took about 2 ms per call on our CPU, so roughly 1.8 hours in all.

**Without the warm-up fix**, as the released verifier samples, a third full run (seed 3) gives -0.50553702(36) and qualifies too. We also ran the released verifier itself for 8,192 samples, with the submitted JAX kernel: -0.5055379(36), and every
local-energy check passes. That run is too short to qualify: its R-hat is 1.23 after 128 sweeps per chain, against 1.02 or less after 2,048.

`logpsi-check` compares the state with amplitudes contracted separately, block by block, from the stored DMRG state. `log.txt` has the DMRG
energies, both scores and that check.

## AI involvement

Claude Code chose the method, wrote the code, ran DMRG on CPU and scored the state with the verifier. jjoshua2 set the goal and approved
the submission.
