# DMRG matrix product state on Hchain/chain_22_O_R2.8_sto6g

A matrix product state of the full STO-6G Hamiltonian, optimised with spin-symmetric DMRG (block2) in the verifier's
Loewdin orbitals, sites in chain order, with 200 spin multiplets per bond (at most about 480 ordinary states). It is
real and conserves electron number and S^z. The verifier takes no MPS files for hydrogen, so the state is a flax
function that contracts the amplitude of each configuration, with a local-energy kernel that contracts <x|H|psi>.

The state is converged: doubling the bond dimension lowers the energy per atom by less than 1e-9 hartree.
The published value is phaseless AFQMC, which is projected and not a bound. Here it lies below the converged DMRG
energy.

| Energy per atom, hartree | |
|---|---:|
| This state, two verifier runs | -0.505325074 +- 1.4e-09 |
| The same state, DMRG's own energy | -0.505325075 |
| Published phaseless AFQMC (Motta et al. 2017) | -0.505409 +- 0.000023 |

It replaces our restricted Hartree-Fock determinant on this row (-0.466647).

## Measurement

Two full-budget runs of the verifier v1.14.3, seeds 11 and 12, 131,072 samples each. They agree within
0.3 sigma. NetKet 3.22.4 skips the burn-in the verifier asks for (verifier issue 2, fixed in NetKet
3.23.0), so these runs carry that fix (`score_burnin.py` in the code folder, which can also make the cross-check's
calls larger, for speed only). The kernel passed the verifier's cross-check in every block. The tails gate warns: the
local energy has heavy tails near the zeros of psi.

Two more full-budget runs of the same state as a C++ function, one of them with `--second` (the other sampler and the
verifier's own local-energy code), give -0.505325073 +- 1.4e-09.

Exact checks: on 6 and 10 atoms the amplitudes reproduce full configuration interaction. The same DMRG gives the
published DMRG energy on 30 atoms and the published FCIQMC energy on 20.

## AI involvement

An AI agent wrote the code, ran the calculations and wrote this text, at the request of the account owner.
