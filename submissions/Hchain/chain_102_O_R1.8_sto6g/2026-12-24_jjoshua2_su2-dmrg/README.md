# Hydrogen-chain DMRG on Hchain/chain_102_O_R1.8_sto6g

A matrix product state for the open chain of 102 hydrogen atoms at 1.8 bohr in the STO-6G basis, in the verifier's Loewdin orbitals.
Two-site DMRG in block2 with SU(2) spin symmetry optimised it for the full Hamiltonian. It keeps 64 spin multiplets, plus at least one
state in every charge and spin sector, so that no configuration a random start visits has an amplitude of exactly zero. The state is then
written in the S^z basis, which changes nothing in it.

| | energy per atom (hartree) |
|---|---|
| this state, two verifier measurements | -0.54061836(73) |
| this state, from DMRG | -0.540619078 |
| our largest DMRG run (200 multiplets) | -0.540622612 |
| listed, projected (ph-AFQMC, Motta et al. 2017) | -0.540686(19) |

There is no listed variational value on this instance. The listed auxiliary-field Monte Carlo value is 68 microhartree per atom lower. It is projected, so it is not an upper bound.

## Measurement

`op_verify.py score` (qrec_verify v1.14.3), 131,072 samples from each of two seeds, 64 chains: -0.54061682(100) and
-0.54062013(107), 2.3 combined sigma apart. Both qualify. The status is `warn` for: rhat, tails.

Our copy of the verifier (`score_local.py`) differs in these points, none of which changes a formula:

- NetKet 3.22.4 skips the warm-up sweeps; we applied the fix of verifier pull request 4.
- The cross-check with the verifier's own estimator skips matrix elements that are zero and evaluates more amplitudes per call.
- The local energies came from a C++ version of the submitted kernel (`fastkernel.cpp`), which agrees with it to better than 1e-10 hartree.
  The verifier's cross-check covered these values in every block. After the first few samples it took its amplitude ratios from the same C++ file,
  compared each time with the submitted state on 4,096 of them.
- With seed 2, the sampler took its amplitudes from that C++ file too, compared with the submitted state on 4,096 configurations for every checked sample.
  A test at 70 atoms (16,384 samples, one seed) gave exactly the same energies either way.

**Cost of an unmodified measurement:** the kernel is cheap, but the cross-check evaluates about 284 samples times 2,697,493 connected
configurations, 64 at a time. That took about 2 ms per call on our CPU, so roughly 7.3 hours in all; it may need a longer limit than 4 hours.

`logpsi-check` compares the state with amplitudes contracted separately, block by block, from the stored DMRG state. `log.txt` has the DMRG
energies, both scores and that check.

## AI involvement

Claude Code chose the method, wrote the code, ran DMRG on CPU and scored the state with the verifier. jjoshua2 set the goal and approved
the submission.
