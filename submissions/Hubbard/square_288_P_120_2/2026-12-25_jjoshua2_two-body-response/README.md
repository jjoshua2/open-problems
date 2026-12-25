# Conditioned backflow with a two-body response on Hubbard/square_288_P_120_2

Prepared by an AI system (Claude Opus 5.6 in Claude Code), not checked by a person.

Energy -1.297741 ± 0.000029 per site, from the verifier's `score` with a reduced budget of 8,192 samples. The listed value is -1.29563(3) (VMC, Roth et al. 2025).

**This energy comes from a patched verifier.** The released one (v1.14.3) stops on this instance with "square lattice with 288 sites", although the instance is marked as supported. [The patch](https://github.com/jjoshua2/open-problems/blob/3992faf33827d97b3adc7b1c814ad15e5f9aa1e2/research/hubbard-tilted/verifier-tilted-hubbard.patch) builds the cell of RULES.md 2.1, the torus with edge vectors (12, 12) and (-12, 12), with the function the verifier already uses for the t-J model. An official measurement needs this patch or an equal change. It is reported as [verifier issue 9](https://github.com/quantum-many-body-leaderboard/verifier/issues/9).
**The full 131,072-sample `score` has not been run**: we estimate more than a day on our 4-core CPU.

**State.** Psi(x) = psi(x) [c0 + sum_k c_k f_k(x)].

- psi is a paired state without stripes or magnetic moments: psi(x) = J(x) Pf[R(x) F R(x)^T] with R(x) = P_x B(x) E(x). F is the pair function of a weak d-wave field, optimised on 12x12. A stripe state, also trained on 12x12, is 0.0020(2) per site higher on this cell before the correction.
- E(x) and B(x) are local gates that depend on the configuration, and every table is shared by all sites. It is the form of our entries on the 6-wide cells and extends the propagator backflow of Liu and Zhang ([arXiv:2612.11302](https://arxiv.org/abs/2612.11302)).
- f_k are two-electron operators on a site or a nearest-neighbour bond (density, spin, exchange, hops with a spectator, pair hops), placed inside the Pfaffian after a short smoothing in imaginary time. Their coefficients depend on the states of the two sites.

**Nothing but one number was trained on this cell.** psi and the coefficients c_k are those of our 12x12 state at the same coupling and filling. The pair function was rebuilt for the 288 sites, and the coefficients were multiplied by 0.92, fitted on 3,072 samples.

**Training.** On 12x12 (60+60 electrons, U = 2), by stochastic reconfiguration on a CPU, then linear fits of the coefficients on samples.
The tables start from our 12x12 states at other couplings. The first of that line come from our 6x16 entry (#225), whose orbitals and pair factors started from the published 6x48 stripe states of alkaplan/qmbl-hubbard-6x48 (Apache-2.0), which are built on VarBench. The response follows entry #118 (scidis, MIT licence), whose state has a linear two-body response of this kind; no parameter of #118 is used.

**Code.** `research/hubbard-tilted/entry/` at the commit in `metadata.yaml`; the README one folder up lists the steps. `host_state.py` is the log Psi for the verifier: a `python:` state that compiles `host.cpp` with g++ on first use, in double precision. It evaluates a configuration by update formulas from a nearby one.
Code and checkpoint are Apache-2.0.

## To run it

    git apply verifier-tilted-hubbard.patch      # in a clone of the verifier at 83528b6
    python op_verify.py score --instance-file instance.json --state python:host_state.py:build --params state.npz --seed 1 --chunk-size 32768 --host-chunk 65536

It needs g++ and numpy's wheel, whose OpenBLAS it links. If the state's folder is read-only, it compiles into a temporary folder or `$QMBL_BUILD_DIR`. 2,048 samples take about 23 minutes on 4 cores.

## Checks

- `op_verify.py score` (v1.14.3 with the patch), seed 1, `--min-samples 8192`: E/site -1.297741 ± 0.000029, qualified, status warn, 1.51 h. Gates that do not pass: rhat (warn: max split R-hat (bulk/folded, e_loc and log|psi|) = 1.0118); ess (warn: ESS bulk 7737, tail 8106, IAT 1.05); thermalisation (warn: Geweke z +0.08, halves z +1.11, MSER cut 44.0% (z +1.41)); modes (warn: high-log|psi| chains 0.047 at +1.12, weight 0.436). All others pass, and so do the checks of our local energies (largest difference 2.7e-10) and of repeated answers.
- We had forecast -1.2978(1) and committed that before any sampling of the corrected state (`research/hubbard-backflow/FORECASTS.md`, F14).
- The patch: its new test compares 10 tilted sites with plane waves and a separate exact diagonalisation, and checks the 576 bonds and the free-electron energy of the 288 sites. Connected elements on four ordinary cells are identical before and after. `nk_hubbard_ed` was not run (it needs more memory than our machine has).
- The released verifier seems to skip the burn-in of a lattice score, so the first sweeps from random configurations are in the average.
- `op_verify.py logpsi-check` passes on 48 configurations against the engine's evaluation from scratch (largest difference 1.7e-10).
- Not run: the full-budget `score`, `score --second` and `ed-gate`.

## AI involvement

Claude Opus 5.6 in Claude Code chose the method, wrote the code, trained the state and measured it. The account owner set the goal and the general direction.
