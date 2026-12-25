# Crystal in three rounds of backflow on HEG2D/square_69_P_69_0_75

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, lengths are in units of rs.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant, all spins are alike

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places: scalars, vectors and tensors. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Why rounds.** Log psi of electrons at low density is, to leading order in 1/sqrt(rs), the action of the path on which they fall back to rest in imaginary time. A round is a step of this path.
- **The crystal knows its order.** Close to melting, the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. A polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q (21 numbers).
- **Orbitals.** phi_j are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The lowest wave of each class lies in the first Brillouin zone; the higher ones have a share that depends on their energy (three numbers). So the zeros of the state are close to those of free electrons that fill the zone.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Ramp towards order.** On the way from disorder to the crystal the exact state has a flat local energy, and there its logarithm climbs steeply with the order. A state trained at rest does not know this: its local energy is 50 to 100 too high on the way and its drive towards order too weak. So U gets -A N (1 - Q/b)^3 for Q < b, with Q the strength of the lattice's waves at the last coordinates, A = 0.43 and b = 0.5. A weaker term of the same kind, -0.0725 N (1 - Q)^3, is always on and makes the slow vibrations of the young crystal settle sooner. Together they cost 0.18 ± 0.06 in the crystal at rest. These numbers were set by hand, not trained.
- **Parameters:** 548 trained numbers, functions of distance and order that keep their meaning in cells of other size, density and spin. **Training:** about 118 steps, 60 of them with the plain form, the rest with the density waves and with the moves that depend on the partners' own neighbours. Each step is scaled by the measured curvature of the energy (`train/train.py`).
- **Provenance:** built from nothing: the start is the crystal of harmonic vibrations, whose pair function and orbitals follow from the dynamical matrix of the lattice (`train/theory.py`, `train/start.py`). The triangular lattice is the one with 69 sites that fits the square cell with the lowest energy. No weights of other states were used.

`state.py` is the whole state. The trainer, the checks and an account of the physics are in the same folder.

## Measurement

**-13491.12 ± 0.07**: one run with the first sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -13491.12 ± 0.07 | 1.0196 |

It qualifies, with status `warn`. Gates that warn: modes: high-log|psi| chains 0.086 at +1.24, weight 1.03; rhat: R-hat 1.0196; tails: Hill tail index 1.04.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -13430.50 ± 0.50. Our other open entry for this instance, [#181](https://github.com/quantum-many-body-leaderboard/open-problems/pull/181) at -13459.10 ± 0.80, is a different state.

**This cell is a crystal, not a liquid.** The triangular lattice shows in every sample: at the last coordinates its shortest waves have on average 72% of the strength they have in a perfect lattice (Q = 0.716, spread 0.109), and the state lies 32 below our open entry. **Settling:** the first tenth of the samples lies 1.4 standard errors from the last half (Geweke z, limit 3). **Our own sampler** gave -13491.22 ± 0.09 (32,768 samples from 512 walkers, moves along the drift) for the same state without the two terms that drive random starts towards order.

**A known flaw:** one number of the pair function of the last round, its value at zero distance, ran away in training to -310. No two electrons of the crystal come that close, so the energy at rest does not feel it, but random starts with close pairs settle more slowly because of it.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
