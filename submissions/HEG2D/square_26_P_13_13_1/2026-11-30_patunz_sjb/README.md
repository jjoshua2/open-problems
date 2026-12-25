# Slater-Jastrow-backflow on HEG2D/square_26_P_13_13_1

A Slater-Jastrow-backflow state for the paramagnetic 2D electron gas, N = 26 (13 up, 13 down), rs = 1,
square cell, Gamma twist. The Slater part is two determinants of real plane-wave orbitals (1, cos k.y,
sin k.y over the closed shell of 13 k per spin) evaluated at backflow coordinates
y_i = r_i + sum_j eta(r_ij) d_ij. The Jastrow factor is a pair term u(r) and a plane-wave term on the first
four shells of G. u and eta are polynomials times (r - L/2)^3 for r < L/2 and zero beyond, one per spin
channel, so both are C^2 and only the nearest image enters; u satisfies the 2D cusp conditions
(du/dr(0) = 1 for antiparallel spins, 1/3 for parallel ones). 36 parameters in all.

The parameters were optimised by stochastic reconfiguration (2000 iterations, 4096 Metropolis chains,
20 all-electron moves per iteration, relative diagonal shift 1e-3, trust region on the step), starting
from the plain plane-wave determinant. The local energy used in training is the verifier's own:
its Ewald sum and its forward-Laplacian kinetic energy (qrec_verify/continuum.py at 382be16).
Code and checkpoint: https://github.com/patunz/qmbl-heg2d (Apache-2.0), with the training log and our
two verifier scores under `results/square_26_P_13_13_1/`.

## Measurement

`energy_per_site` and `sigma_per_site` come from 1000 blocks after training with the parameters fixed.
Each block is the mean local energy over 4096 chains after 20 all-electron Gaussian moves at about 50 %
acceptance. sigma is the largest standard error over successive pairwise blocking levels. The raw output
is in `log.txt`, together with the output of `op_verify.py logpsi-check` (16 configurations, max
|d log|psi|| 7e-15, phase difference 0).

For reference, two `op_verify.py score` runs on our side (seeds 1 and 2, 65,536 samples each) gave
-0.196164(88) and -0.196040(87), combined -0.196101(62), with status `warn` for the Hill tail index
of the local energy (2.60) and every other gate passing.

## AI involvement

An AI system (Claude Opus 5.5 in Claude Code) chose the instance, wrote the state and the optimiser, ran
them, and found and fixed a sampler bug on the way. A person approved the target, the compute spending
and the submission.
