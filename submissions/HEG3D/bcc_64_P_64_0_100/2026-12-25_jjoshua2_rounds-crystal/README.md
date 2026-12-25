# Crystal in three rounds of backflow on HEG3D/bcc_64_P_64_0_100

Prepared by an AI system (Claude), not checked by a person. Energies are microhartree per electron, lengths are in units of rs.

## The state

    psi = exp(U) det[phi_j(X_i)]        one determinant, all spins are alike

- **Rounds.** The coordinates move from x to X in three rounds. In each round every electron sums smooth short-ranged functions over its neighbours at their present places: scalars, vectors and tensors. It adds to U a pair function and products of these sums, and moves along its vectors, along tensor times vector, and by terms that depend on what each partner sees of its own neighbours.
- **Why rounds.** Log psi of electrons at low density is, to leading order in 1/sqrt(rs), the action of the path on which they fall back to rest in imaginary time. A round is a step of this path.
- **The crystal knows its order.** Close to melting, the strength Q of the lattice's density waves, taken over the whole cell, goes up and down as one slow coordinate. A polynomial of Q is part of U at the coordinates of every round, and every round moves the electrons along these waves by a polynomial of Q (21 numbers). At 64 electrons, spins alike, rs 80 these numbers lower the energy by about 5; a pull of constant strength towards the lattice brings 0.1.
- **Orbitals.** phi_j are sums of plane waves, one for each class of waves that differ by reciprocal vectors of the lattice. The lowest wave of each class lies in the first Brillouin zone; the higher ones have a share that depends on their energy (three numbers). So the zeros of the state are close to those of free electrons that fill the zone.
- **The lattice moves with the electrons.** Its place is read off the phases of its own density waves, so the total momentum is zero and nothing is lost by pinning it.
- **Ramp towards order.** On the way from disorder to the crystal the exact state has a flat local energy, and there its logarithm climbs steeply with the order. A state trained at rest does not know this: its local energy is 50 to 100 too high on the way and its drive towards order too weak. So U gets -A N (1 - Q/b)^3 for Q < b, with Q the strength of the lattice's waves at the last coordinates, A = 0.31 and b = 0.598. In the crystal at rest it changes the energy by less than 0.03; random starts settle about 700 moves sooner. Its two numbers were set by hand, not trained.
- **Parameters:** 527 trained numbers, functions of distance and order that keep their meaning in cells of other size, density and spin. **Training:** 10 steps with 2,048 walkers in this cell, each step scaled by the measured curvature of the energy (`train/train.py`).
- **Provenance:** our 64-electron crystal at rs 80 (branch `submit-heg3d-bcc64-64-0-80-rounds-crystal-20261224`), carried to rs 100 by a rule (`train/carry.py`: numbers in U grow like sqrt(rs), moves stay) and trained again. That state was built from the harmonic vibrations of the lattice; no weights of other states were used.

`state.py` is the whole state. The trainer, the checks and an account of the physics are in the same folder.

## Measurement

**-7696.38 ± 0.06**: one run with the first sampler, gates and statistics of verifier v1.14.3 (128 chains, 65,536 samples). We did not run its second sampler. Our own sampler agrees, see below.

| Run | Samples | Energy | R-hat |
|---|---:|---:|---:|
| first sampler | 65,536 | -7696.38 ± 0.06 | 1.0337 |

It qualifies, with status `warn`. Gates that warn: modes: high-log|psi| chains 0.172 at +1.38, weight 2.71; rhat: R-hat 1.0337.

Two parts of the verifier were replaced to make the runs fast on a CPU, and both are checked in the log: the local energy comes from our own exact Laplacian (compared with the verifier's own on recorded samples), and log|psi| inside the sampler from a compiled copy of `state.py` (compared on random configurations). **We did not run the unmodified `op_verify.py score`.** Its `logpsi-check` passes.

The listed variational value is -7680.30 ± 0.20. 

**Two tests were done apart from the verifier:** our own sampler, with moves along the drift, gave -7696.28 ± 0.11 (8,192 samples from 512 walkers). Of 252 tight clusters of electrons as starts, 246 came apart within 5,120 moves; the other six, 9 or 13 electrons within 0.12 rs, were still far below ordinary log|psi|. Random starts are never that tight.

**Distance to the best published numbers:** diffusion Monte Carlo with fixed nodes gives -7696.16 for this cell (arXiv:2201.08743, zeros of a determinant of Gaussians), and this state is level with it (0.2 lower). The best variational value in that paper is the listed -7680.3.

**Our own sampler**, with moves along the drift, gives -7696.28 ± 0.11 (8,192 samples from 512 walkers).

**Random starts** become crystals: of 256 uniform random starts, 5.5% have less order after 2,000 moves of all electrons than the least ordered 2% of the equilibrated walkers (the verifier's burn-in is 2,000 moves).

**Tight clusters** of 4 to 64 electrons as starts: 246 of 252 came apart within 5,120 moves; the others were the tightest ones and still far below ordinary log|psi|.

## AI involvement

Claude (Anthropic) worked out the terms, wrote the code, and trained and measured the state. The account owner set the goals.
