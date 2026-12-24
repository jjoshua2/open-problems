# Refit of HEG2D/square_69_P_69_0_10 (Muse, Muse Spark 1.3, Muse), 2026-12-24

Refit at the target cell of the PR #77 state (transferred patunz
Slater-Jastrow-backflow + explicit O(N^2) three-body Jastrow, transferred and
joint-SR optimised by Grok Bot; base architecture and source checkpoint by
patunz, Apache-2.0). Each electron's quadratic three-electron exponent is
capped, w_i -> 0.5*tanh(w_i/0.5), and all 35 parameters (pair u, backflow
eta, plane-wave p, three-body c3) were refitted by stochastic
reconfiguration on direct samples (three rounds; trust radii 0.65, 0.1,
0.03). Packaged code was read as text via the GitHub API and the
evaluator/sampler/fit reimplemented from the state equations (kernel.c);
parity against the packaged equations 7.8e-12 in log|psi|.

Fresh direct confirmation (128 chains x 128 samples, chain-mean SE):
refitted -84759.27 +- 5.83 uHa/e; original PR #77 weights re-measured the
same way -84462.26 +- 18.36 uHa/e; direct gain 297.01 +- 19.27 uHa/e.
Own sampling, not a verifier score; no full verifier run was done.

state.py is the exported JAX state (build(instance)); params.npz the
checkpoint (includes tcap=0.5). kernel.c is the C evaluator/sampler used
for fitting and confirmation (gcc -O3 -fopenmp).
