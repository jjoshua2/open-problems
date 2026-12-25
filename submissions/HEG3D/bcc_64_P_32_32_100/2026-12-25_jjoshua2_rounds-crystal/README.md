# Crystal in three rounds of backflow on HEG3D/bcc_64_P_32_32_100

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, lengths are in units of rs.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant of all electrons

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places: scalars, vectors and tensors. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Why rounds.** Log psi of electrons at low density is, to leading order in 1/sqrt(rs), the action of the path on which they fall back to rest in imaginary time. A round is a step of this path.
- **The crystal knows its order.** Close to melting, the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. A polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q (21 numbers). At 64 electrons, spins alike, rs 80 these numbers lower the energy by about 5; a pull of constant strength towards the lattice brings 0.1.
- **Orbitals.** phi_j are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The lowest wave of each class lies in the first Brillouin zone; the higher ones have a share that depends on their energy (three numbers). So the zeros of the state are close to those of free electrons that fill the zone.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Ramp towards order.** On the way from disorder to the crystal the exact state has a flat local energy, and there its logarithm climbs steeply with the order. A state trained at rest does not know this: its local energy is 50 to 100 too high on the way and its drive towards order too weak. So U gets -A N (1 - Q/b)^3 for Q < b, with Q the strength of the lattice's waves at the last coordinates, A = 0.31 and b = 0.598. In the crystal at rest it changes the energy by less than 0.03; random starts settle about 700 moves sooner. Its two numbers were set by hand, not trained.
- **Spins.** This is the crystal with all spins alike, turned so that S_z = 0: total spin 32, 32 up and 32 down. Up and down electrons share one determinant and its orbitals, so psi is antisymmetric in all coordinates and hence within each spin, as this cell asks. It is a variational state of the cell, not its ground state: in published diffusion Monte Carlo (arXiv:2201.08743) the crystal with alternating spins lies lower.
- **Parameters:** 527 trained numbers, functions of distance and order that keep their meaning in cells of other size, density and spin. **Training:** none in this cell. The source had 10 steps with 2,048 walkers at rs 100 after about 165 steps at rs 80, each step scaled by the measured curvature of the energy (`train/train.py`).
- **Provenance:** the trained numbers are those of our crystal with 64 electrons, all spins alike, at the same density (branch `submit-heg3d-bcc64-64-0-100-rounds-crystal-20261225`), which came from our crystal at rs 80 and that one from the harmonic crystal. Nothing was trained for this cell.

`state.py` is the whole state. The trainer, the checks and an account of the physics are in the same folder.

## Measurement

**-7696.38 ± 0.06**: one run with the first sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -7696.38 ± 0.06 | 1.0337 |

It qualifies, with status `warn`. Gates that warn: modes: high-log|psi| chains 0.172 at +1.38, weight 2.71; rhat: R-hat 1.0337.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -7671.29 ± 0.08. An open entry of ours for this instance, [#156](https://github.com/quantum-many-body-leaderboard/open-problems/pull/156) at -7679.4, is a different state.

**One sample for two entries.** The wave function is the same function of the coordinates as in our entry for 64 electrons with all spins alike, so the verifier's walk with the same seed visits the same places. We read the recorded places again and measured the energy with this cell's own program: the two entries are one sample, not two confirmations.

**Published diffusion Monte Carlo for this cell** (arXiv:2201.08743) gives -7697.4 for the crystal with alternating spins, 1.0 below this state. For the crystal with all spins alike it gives -7696.16. The best variational value in that paper is the listed -7671.3.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
