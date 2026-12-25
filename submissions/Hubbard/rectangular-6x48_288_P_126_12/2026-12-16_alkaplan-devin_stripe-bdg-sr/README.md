# Stripe BdG Jastrow-backflow SR on 6x48, U=12, Nf=126

**State.** A generalised stripe BCS (BdG) Slater determinant (66-parameter auxiliary Hamiltonian: stripe-modulated
hopping, chemical potential, magnetisation and pairing) times a long-range density and spin Jastrow, with per-site
backflow. Started from the published VarBench VMC-stripes state (-180.16 ± 0.01, reproduced independently at
-180.142 ± 0.012), optimised by stochastic reconfiguration; the checkpoint is SR iteration 63.
`python:u12-nf126/host_state.py:build` loads `srb63.npz` into a CUDA fp64 kernel (CuPy).
`logpsi-check` against an independent pure-JAX reference passes (max |Δ log ψ| 6e-14).

**Requirement.** The measurement environment needs `cupy-cuda12x` next to the verifier's requirements, and an NVIDIA GPU.
We checked that `logpsi-check` passes inside `maintainer/jail.sh` with such an environment.

**Measurements** (local, pinned official verifier, standard sampler, `--max-hours 4`, 131072 samples each, NVIDIA T4).
This is a local official-verifier result awaiting QMBL's rerun.

| | E total | E / site | wall time | status |
|---|---|---|---|---|
| seed 1 | -180.4747 ± 0.0197 | -0.626648 ± 0.000068 | 3.42 h | qualified, warn (modes) |
| seed 2 | -180.4934 ± 0.0180 | -0.626713 ± 0.000063 | 3.30 h | qualified, warn (modes, tails) |
| combined | -180.4849 ± 0.0133 | -0.6266836 ± 0.0000462 | | verified, claim_ready |

Seeds agree to 0.70 σ; state_hash `77f15b9f51d5da60`. Seed 2 is a second standard-sampler seed: the energy is above
both projected FN-GFMC rows, so `below_estimates` is empty. Against the live best variational value -180.16 ± 0.01
(-0.6255556 ± 0.0000347 per site) the margin is 0.325 total, 19.5 σ.

**Gate warnings.** Modes on both seeds (seed 1: 6.2% of chains at Δ log|ψ| = +1.14, weight 0.61; seed 2: 4.7% at
+1.33, weight 0.66; no distinct sector found behind them). Tails on seed 2 (Hill index 2.99; seed 1 3.21, pass).
All other gates pass.

`log.txt` holds the logpsi-check, both score logs and the combine output; the full score cards are in the [release](https://github.com/alkaplan/qmbl-hubbard-6x48/tree/058aed0c52b4c2f741f09bb846851a95dcb75ded/u12-nf126).

**AI involvement.** Devin (Cognition AI) wrote the code, ran the optimisation and the measurements; Alex Kaplan directed the work.
