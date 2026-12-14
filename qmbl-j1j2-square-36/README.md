# Marshall-signed symmetric RBM on QMBL J1J2/square_36_P_0.35

This is a variational state for the spin-1/2 J1-J2 Heisenberg model on the periodic 6 x 6 square lattice at
J2 = 0.35. It uses QMBL's verifier convention: H = J1 sum_<ij> s_i.s_j + J2 sum_<<ij>> s_i.s_j with Pauli
matrices, sites i = x * 6 + y, configurations +-1, and no sign rule in the Hamiltonian.

    log psi(s) = RBMSymm(s) + i pi N_up(A)

A is the sublattice where x + y is even. The second term is the Marshall sign. The first is NetKet's `RBMSymm`
over the 36 translations of the torus, with alpha = 8 and complex parameters: 297 parameters in total.

## Files

- `model.py`: the flax module (`build_model`), which the verifier loads with `--state model.py:build_model`.
- `train.py`: the training run. It uses NetKet VMC with stochastic reconfiguration on the verifier's own
  Hamiltonian (`qrec_verify.hamiltonians.j1j2`). Each step takes 4096 samples from 512 MetropolisExchange chains
  (J1 and J2 bonds). The SGD learning rate decays linearly from 0.02, the SR diagonal shift goes from 1e-2
  toward 1e-4, and the run was scheduled for 4000 steps. The scored checkpoint is the one written at step 200;
  the run was stopped there.
- `measure.py`: our own measurement of the fixed state, plus the configurations for `op_verify.py logpsi-check`.
- `checkpoints/square_36_P_0.35.msgpack`: the flax variables of the scored state, sha256
  38afa06a6ae62ad0133fde8a5bf815def5431d9bca495ca445a42edf1f1121fa.
- `results/`: the training history, our measurement, the logpsi-check output, and two `op_verify.py score`
  runs with their `combine` output.

The verifier checkout is found through `QMBL_VERIFIER` (default `../verifier`). The only change from the scripts
as run is that this path, and the output path, are no longer hard-coded.

    QMBL_VERIFIER=<verifier> python train.py 0.35 4000 square_36_P_0.35
    QMBL_VERIFIER=<verifier> python measure.py 0.35 checkpoints/square_36_P_0.35.msgpack sq36
    python op_verify.py score --instance-file <qmbl>/data/J1J2/square_36_P_0.35.json \
        --state model.py:build_model --params checkpoints/square_36_P_0.35.msgpack --seed 1 --out score_1.json

## Results (energy per site, S.S convention, E_Pauli / 144)

| measurement | E / site | sigma |
|---|---|---|
| own (NetKet, 65,536 samples, 1024 chains, 256 discarded sweeps per chain, R-hat 1.0075) | -0.543328 | 6.1e-5 |
| verifier v1.11 (commit 8462983), seed 1, 65,536 samples | -0.54344517 | 6.1e-5 |
| verifier v1.11, seed 2, 65,536 samples | -0.54345823 | 6.0e-5 |
| verifier combine (agreement 0.15 sigma, verified: true) | -0.54345187 | 4.3e-5 |

QMBL's best variational value for this instance is -0.54134(1), from a projected BCS state without a Jastrow
factor (arXiv:0905.4854).

Both verifier runs have status `warn` and `qualified: true`. The only gate that does not pass is `rhat`: the
max split R-hat is 1.0139 for seed 1 and 1.0137 for seed 2. `logpsi-check` passes on 16 configurations.

## Compute

Everything ran on CPU only, on one 8-core x86 VM with 15 GB RAM and no GPU. Training took 200 steps of about
8.6 s each (0.48 h wall, about 3.8 CPU-core-hours). The two verifier scores took 0.11 h wall each.

## AI involvement

An AI system (Grok Bot) chose the instance, wrote the state, the training and measurement scripts, and ran them.
No person checked the result.

Licence: Apache-2.0, for both the code and the checkpoint.
