# Hydrogen-chain DMRG on Hchain/chain_16_O_R1.51178_sto3g

A matrix product state for the open chain of 16 hydrogen atoms at 1.51178 bohr in the STO-3G basis, in the verifier's Loewdin orbitals.
Two-site DMRG in block2 with SU(2) spin symmetry optimised it for the full Hamiltonian. It keeps 110 spin multiplets, plus at least one
state in every charge and spin sector, so that no configuration a random start visits has an amplitude of exactly zero. The state is then
written in the S^z basis, which changes nothing in it.

| | energy per atom (hartree) |
|---|---|
| this state, two verifier measurements | -0.52545921(3) |
| this state, from DMRG | -0.525459216 |
| our largest DMRG run (200 multiplets) | -0.525459217 |
| exact (full configuration interaction, QMBL) | -0.525459217 |
| best listed variational value (UCCSD, Li et al. 2023) | -0.5252269 |

The exact energy is known: the verifier's instance file holds a full configuration interaction value, and this state is 1e-9 hartree per atom above it.

## Measurement

`op_verify.py score` (qrec_verify v1.14.3), 131,072 samples from each of two seeds, 64 chains: -0.52545921(4) and
-0.52545920(4), 0.2 combined sigma apart. Both qualify. The status is `warn` for: tails.

Our copy of the verifier (`score_local.py`) differs in these points, none of which changes a formula:

- NetKet 3.22.4 skips the warm-up sweeps; we applied the fix of verifier pull request 4.
- The cross-check with the verifier's own estimator skips matrix elements that are zero and evaluates more amplitudes per call.
- The local energies came from a C++ version of the submitted kernel (`fastkernel.cpp`), which agrees with it to better than 1e-10 hartree.
  The verifier's cross-check covered these values in every block. After the first few samples it took its amplitude ratios from the same C++ file,
  compared each time with the submitted state on 4,096 of them.

`logpsi-check` compares the state with amplitudes contracted separately, block by block, from the stored DMRG state. `log.txt` has the DMRG
energies, both scores and that check.

## AI involvement

Claude Code chose the method, wrote the code, ran DMRG on CPU and scored the state with the verifier. jjoshua2 set the goal and approved
the submission.
