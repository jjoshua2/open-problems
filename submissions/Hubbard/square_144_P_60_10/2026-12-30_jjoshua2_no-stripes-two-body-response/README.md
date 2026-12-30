# Conditioned backflow without stripes, with a two-body response, on Hubbard/square_144_P_60_10

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -0.765554 ± 0.000050 per site, 131,072 samples, from our own verifier run.
The listed value is -0.76179(5) (VMC with hidden fermion Pfaffian states, Roth et al. 2025). Our earlier entry on this instance, #253, is a different state, with stripes: -0.765174(79).

**State.** Psi(x) = psi(x) [c0 + sum_k c_k f_k(x)].

- psi is a paired state without stripes or magnetic moments: psi(x) = J(x) Pf[R(x) F R(x)^T] with R(x) = P_x B(x) E(x). F is the pair function of a weak d-wave field and is optimised with the rest.
- E(x) and B(x) are local gates that depend on the configuration, and every table is shared by all sites. It is the form of our entries on the 6-wide cells and extends the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)).
- f_k are two-electron operators on a site or a nearest-neighbour bond (density, spin, exchange, hops with a spectator, pair hops), placed inside the Pfaffian after a short smoothing in imaginary time. Their coefficients depend on the states of the two sites.

**What is new against #253.** The order. Before the response the state without stripes is level with the stripe or above it. The response lowers it by about 0.004 per site, the stripe by 0.002 to 0.003, and that turns the order round.

**Training.** Stochastic reconfiguration on this cell on a CPU (30 steps of 5,120 samples), then two linear fits of the coefficients, on 5,120 samples of psi, then on 10,240 samples of the corrected state (326 coefficients).
The tables start from our 12x12 stripe state at U = 10 (#253). The first of that line come from our 6x16 entry (#225), whose orbitals and pair factors started from the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench. The response follows entry #118 (scidis, MIT licence), whose state has a linear two-body response of this kind; no parameter of #118 is used.

**Code.** `research/hubbard-backflow/entry/no-stripes/square_144_P_60_10/` at the commit in `metadata.yaml`; the training scripts are listed in `research/hubbard-backflow/entry/response/README.md` and `research/hubbard-tilted/README.md`. `host_state.py` is the log Psi for the verifier: a `python:` state that compiles `host.cpp` with g++ on first use, in double precision.
Code and checkpoint are Apache-2.0.

## To run it

    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --chunk-size 32768 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. It keeps the matrices of up to 128 chains, about 2 GB of memory.

## Checks

Verifier: jjoshua2/verifier 2.10.0 at 248067c, a fork of v1.14.3 with the warm-up of lattice runs restored.

- First sampler, seed 1294743926: E/site -0.765554 ± 0.000050, 131,072 samples, status warn, 9.0 h (next to another run). Gates that do not pass: tails (warn: Hill tail index 2.59 (sqrt-n 2.75, 0.1% 2.59)).
- An earlier pair of this state (seed 3094036547) stopped at 92,160 of 131,072 samples of its first run when the machine ran out of memory: -0.765576(62) at 90,112 samples. The verifier does not continue such a run, so this pair has new seeds. The only change is the number of chains that `host.cpp` keeps in memory.
- The checks of our local energies pass (largest difference 4.6e-12).
- `logpsi-check` passes on 48 configurations against the engine's evaluation from scratch (largest difference 8.3e-14).
- Our own sampler gave -0.76582(17) from 10,240 samples before these runs. Our forecast (F17 in `research/hubbard-backflow/FORECASTS.md`, committed before the training) called the stripe the more likely winner and was wrong.
- Not run: `ed-gate` and a run of the unchanged upstream verifier. The second sampler (`score --second`) was started but has not finished, so this is not a verified pair.

## AI involvement

Claude Opus 5.6 in Claude Code chose the method, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
