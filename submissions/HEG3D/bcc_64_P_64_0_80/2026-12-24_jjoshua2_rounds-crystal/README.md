# Crystal in three rounds of backflow on HEG3D/bcc_64_P_64_0_80

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, lengths are in units of rs.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant, all spins are alike

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places: scalars, vectors and tensors. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Why rounds.** Log psi of electrons at low density is, to leading order in 1/sqrt(rs), the action of the path on which they fall back to rest in imaginary time. A round is a step of this path.
- **The crystal knows its order.** Close to melting, the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. A polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q (21 numbers). At 64 electrons, spins alike, rs 80 these numbers lower the energy by about 5; a pull of constant strength towards the lattice brings 0.1.
- **Orbitals.** phi_j are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The lowest wave of each class lies in the first Brillouin zone; the higher ones have a share that depends on their energy (three numbers). So the zeros of the state are close to those of free electrons that fill the zone.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Ramp towards order.** On the way from disorder to the crystal the exact state has a flat local energy, and there its logarithm climbs steeply with the order. A state trained at rest does not know this: its local energy is 50 to 100 too high on the way and its drive towards order too weak. So U gets -A N (1 - Q/b)^3 for Q < b, with Q the strength of the lattice's waves at the last coordinates, A = 0.31 and b = 0.55. In the crystal at rest it changes the energy by less than 0.03; random starts settle about 700 moves sooner. Its two numbers were set by hand, not trained.
- **Parameters:** 527 trained numbers, functions of distance and order that keep their meaning in cells of other size, density and spin. **Training:** about 165 steps with 2,048 walkers, each step scaled by the measured curvature of the energy (`train/train.py`). The order of the crystal, the moves that depend on the partners' own neighbours and the density waves were added in stages.
- **Provenance:** built from nothing: the start is the crystal of harmonic vibrations, whose pair function and orbitals follow from the dynamical matrix of the lattice (`train/theory.py`, `train/start.py`; -9379.9 without any sampling). No weights of other states were used.

`state.py` is the whole state. The trainer, the checks and an account of the physics are in the same folder.

## Measurement

**-9441.76 ± 0.12**: one run with the first sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -9441.76 ± 0.12 | 1.0314 |

It qualifies, with status `warn`. Gates that warn: modes: high-log|psi| chains 0.172 at +1.37, weight 2.65; rhat: R-hat 1.0314; tails: Hill tail index 2.49.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -9408.60 ± 0.10. An earlier open entry of ours for this instance, [#159](https://github.com/quantum-many-body-leaderboard/open-problems/pull/159) at -9416.2 ± 0.7 (a crystal of Gaussian orbitals with backflow), is a different state.

**The settling check decided the last term.** The same state without the ramp towards order gave -9441.79 ± 0.12 in an equal run (65,536 samples) that passed too, but its Geweke z was 2.91, just inside the limit of 3: some chains became crystals late. With the ramp z is 0.17, and the energy is the same.

**Two tests were done without the ramp:** our own sampler, with moves along the drift, gave -9441.5 ± 0.7 (32,768 samples from 512 walkers). Of 252 tight clusters of electrons as starts, 247 came apart within 5,120 moves; the other five, 13 electrons within 0.12 rs, were still far below ordinary log|psi|. Random starts are never that tight.

**Distance to the best published number:** diffusion Monte Carlo with fixed nodes gives -9443.40 for this cell (arXiv:2201.08743), so this state leaves 1.6 to it. The best variational value there is the listed -9408.6.

**Random starts** become crystals: of 256 uniform random starts, 1.2% have less order after 2,000 moves of all electrons than the least ordered 2% of the equilibrated walkers (the verifier's burn-in is 2,000 moves).

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
