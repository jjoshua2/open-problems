# Striped conditioned backflow with a two-body response on Hubbard/square_144_P_60_10

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.765174 ± 0.000079 per site, from a run of the verifier's `score` with a reduced budget of 32,768 samples. **The full 131,072-sample `score` has not been run**: we estimate about five hours on our 4-core CPU.
The listed value is -0.76179(5) (VMC with hidden fermion Pfaffian states, Roth et al. 2025).

**State.** Psi(x) = psi(x) [c0 + sum_k c_k f_k(x)].

- psi is a stripe state, one determinant for both spins times a Jastrow factor: psi(x) = J(x) det[P_x B(x) E(x) Phi]. Phi holds the 120 occupied orbitals of stripes with charge period 6. E(x) and B(x) are local gates that depend on the configuration, and every table is shared by all sites. It is the form of our entries on the 6-wide cells and extends the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)). The code stores it as a Pfaffian, which gives the same amplitudes; no electron pairing is built in.
- f_k are two-electron operators on a site or a nearest-neighbour bond (density, spin, exchange, hops with a spectator, pair hops), placed inside the determinant after a short smoothing in imaginary time (0.4). Their coefficients depend on the states of the two sites, and on the direction of the bond: 326 numbers.

It is the response of our 6x16 and 8-wide entries. The coefficients were fitted on this cell alone.

**Training.** psi by stochastic reconfiguration on a CPU, first on 6x12, then widened to this cell. The coefficients by two linear fits, on 8,192 samples of psi and then on 5,120 samples of the corrected state. No other entry's checkpoint was used.

**Code.** `research/hubbard-backflow/entry/response/` at the commit in `metadata.yaml`; its README lists the steps. `host_state.py` is the log Psi for the verifier: a `python:` state that compiles `host.cpp` with g++ on first use, in double precision. It evaluates a configuration by update formulas from a nearby one.
Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --chunk-size 32768 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. 2,048 samples take under 5 minutes on 4 cores.

## Checks

- `op_verify.py score` (verifier v1.14.3), seed 1, `--min-samples 32768`: E/site -0.765174 ± 0.000079, qualified, status warn, 1.15 h. Two gates warn: tails (Hill index 2.94; an index above 2 means the variance exists, but rare samples next to a zero of Psi widen the distribution) and modes (one chain of 64 at higher log|psi|). All others pass, and so do the checks of our local energies (largest difference 4.4e-10) and of repeated answers.
- We had forecast -0.7651(2) from held-out samples and committed that before this run (`FORECASTS.md`, F11).
- The released verifier seems to skip the burn-in of a lattice score, so the first sweeps from random configurations are in the average.
- Two other states on this cell for comparison, also from us: the same psi with a local-energy factor has -0.764632 ± 0.000072 (verifier, 16,384 samples), and psi after the first fit alone has -0.76465 ± 0.00016 (our own sampler, 5,120 samples). psi itself has -0.76243 ± 0.00016.
- `op_verify.py logpsi-check` passes on 48 configurations against the engine's evaluation from scratch (largest difference 1.8e-14).
- psi written as a Pfaffian agrees with the determinant engine to 1e-12 in the local energies on 16 configurations, with the same signs.
- Not run: the full-budget `score`, `score --second` and `ed-gate`.

## AI involvement

Claude Opus 5.6 in Claude Code chose the method, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
