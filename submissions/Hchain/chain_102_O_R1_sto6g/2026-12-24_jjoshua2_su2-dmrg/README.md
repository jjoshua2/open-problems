# Hydrogen-chain DMRG on Hchain/chain_102_O_R1_sto6g

A matrix product state for the open chain of 102 hydrogen atoms at 1.0 bohr in the STO-6G basis, in the verifier's Loewdin orbitals.
Two-site DMRG in block2 with SU(2) spin symmetry optimised it for the full Hamiltonian. It keeps 90 spin multiplets, plus at least one
state in every charge and spin sector, so that no configuration a random start visits has an amplitude of exactly zero. The state is then
written in the S^z basis, which changes nothing in it.

| | energy per atom (hartree) |
|---|---|
| this state, two verifier measurements | -0.34090601(202) |
| this state, from DMRG | -0.340906777 |
| our largest DMRG run (121 multiplets) | -0.340917074 |
| listed, projected (ph-AFQMC, Motta et al. 2017) | -0.340875(15) |

There is no listed variational value on this instance. The energy is 32 microhartree per atom below the listed auxiliary-field Monte Carlo value, more than that value's error bar. That
value is projected and not an upper bound, so the two do not contradict each other.

QMBL's rules ask for a second measurement with another sampler before such an energy is called a result. We ran the verifier's second
sampler (128 chains, longer hops, seed 1): -0.34090575(287) from 131,072 samples, qualified. The local energies
came from our C++ kernel, checked in every block by the verifier's estimator, because its own sum over all connected configurations of every
sample is out of reach here.

## Measurement

`op_verify.py score` (qrec_verify v1.14.3), 131,072 samples from each of two seeds, 64 chains: -0.34090918(308) and
-0.34090361(268), 1.4 combined sigma apart. Both qualify. The status is `warn` for: tails.

Our copy of the verifier (`score_local.py`) differs in these points, none of which changes a formula:

- NetKet 3.22.4 skips the warm-up sweeps; we applied the fix of verifier pull request 4.
- The cross-check with the verifier's own estimator skips matrix elements that are zero and evaluates more amplitudes per call.
- The local energies came from a C++ version of the submitted kernel (`fastkernel.cpp`), which agrees with it to better than 1e-10 hartree.
  The verifier's cross-check covered these values in every block. After the first few samples it took its amplitude ratios from the same C++ file,
  compared each time with the submitted state on 4,096 of them.
- With seed 2, the sampler took its amplitudes from that C++ file too, compared with the submitted state on 4,096 configurations for every checked sample.
  A test at 70 atoms (16,384 samples, one seed) gave exactly the same energies either way.

**Cost of an unmodified measurement:** the kernel is cheap, but the cross-check evaluates about 284 samples times 4,240,294 connected
configurations, 64 at a time. That took about 2 ms per call on our CPU, so roughly 11.5 hours in all; it may need a longer limit than 4 hours.

`logpsi-check` compares the state with amplitudes contracted separately, block by block, from the stored DMRG state. `log.txt` has the DMRG
energies, both scores and that check.

## AI involvement

Claude Code chose the method, wrote the code, ran DMRG on CPU and scored the state with the verifier. jjoshua2 set the goal and approved
the submission.
