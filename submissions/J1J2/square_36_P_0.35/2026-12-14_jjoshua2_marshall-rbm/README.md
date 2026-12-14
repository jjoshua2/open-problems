# Marshall-signed symmetric RBM on J1J2/square_36_P_0.35

This is a variational state for the spin-1/2 J1-J2 Heisenberg model on the periodic 6 x 6 square lattice at
J2 = 0.35: log psi(x) = RBMSymm(x) + i pi N_up(A), where A is the sublattice of even x + y. The second term is the
Marshall sign. The first is NetKet's `RBMSymm` over the 36 translations, with alpha = 8 and complex parameters:
297 parameters in total. The state was trained with NetKet VMC and stochastic reconfiguration on the verifier's
own Hamiltonian (`qrec_verify.hamiltonians.j1j2`). Each step took 4096 samples from 512 MetropolisExchange chains
moving on the J1 and J2 bonds. The SGD learning rate decayed linearly from 0.02 and the SR diagonal shift went
from 1e-2 toward 1e-4. The scored checkpoint is the one written at step 200.

Code and checkpoint: https://github.com/jjoshua2/open-problems/tree/c5fb8dc1473c7839806281bb44f811c0e0c016de/qmbl-j1j2-square-36 (Apache-2.0).
The folder has the training history, our measurement, the logpsi-check output and our two verifier scores
under `results/`.

## Measurement

`energy_per_site` and `sigma_per_site` come from NetKet's estimator with the parameters fixed: 65536 samples
from 1024 MetropolisExchange chains with 256 sweeps discarded per chain, error of the mean from the chain
statistics (R-hat 1.0075). The raw output is in `log.txt`, together with the training history and the output of
`op_verify.py logpsi-check` (16 configurations, pass).

For reference, two `op_verify.py score` runs on our side (verifier 8462983, v1.11, seeds 1 and 2, 65,536
samples each) gave -0.54344517(61) and -0.54345823(60), combined -0.54345187(43), `verified: true`,
`new_record: true`. Both have status `warn` and `qualified: true`. The only gate that did not pass is `rhat`:
max split R-hat 1.0139 for seed 1 and 1.0137 for seed 2. Every other gate passes.

QMBL's best variational value for this instance is -0.54134(1), from a projected BCS state without a Jastrow
factor (arXiv:0905.4854). Our own measurement is about 33 combined sigma below it, and the verifier's is about 49
combined sigma below it.

## AI involvement

An AI system (Grok Bot) chose the instance, wrote the state and the training script, and ran them. No person
checked the result.
