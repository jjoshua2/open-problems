# Neural Jastrow residual experiment — HEG2D rs=50

This branch is an experimental extension of the frozen, entrant-side verifier-qualified 49-parameter state at commit b0f80c4f55128d35eff73a30f67d0d1f332e3238. It does not replace the original submission. A shared 12-input, 64-hidden-unit tanh network is summed over electrons and added to log|psi|; 896 trainable neural parameters (945 including 49 frozen base parameters). Inputs are six smooth periodic radial-density features for each of parallel and antiparallel spin. The positive multiplicative residual preserves the base nodal surface, same-spin antisymmetry, periodicity and cusp slopes. Initially all output weights are zero. The SR optimizer first trains the readout, then all network weights, using analytic parameter and coordinate derivatives. The base stays frozen.

## Reproduction

From this directory (use the environment in the parent requirements.txt):
```sh
python check_neural.py --state ../final_state.npz
python neural_train.py --init ../final_state.npz --iters 24 --chains 24 --samples 128 --out trial
python average.py --base ../final_state.npz --out trial_avg.npz trial_0{16,17,18,19,20,21,22,23}.npz
python paired_eval.py --state trial_avg.npz --seed 780922 --chains 40 --samples 640 --out paired1
python neural_train.py --init trial_avg.npz --seed 132809 --iters 24 --chains 32 --samples 256 --burn 10000 --thin 20 --rate 120 --reg .045 --trust .035 --readout-iters 0 --out refine
python average.py --base ../final_state.npz --out refine_avg.npz refine_0{16,17,18,19,20,21,22,23}.npz
```
The original first averaging operation also averaged identical frozen baseline arrays, changing a few large polynomial coefficients by <=1.46e-11 through floating-point roundoff; average.py preserves the exact original arrays instead. Any reproduction of the optimizer may differ at the numerical level across machines.

## First pilot

24 measured batches of 3072 configurations each, 120.19 s wall time including compilation. A preselected final-eight checkpoint average was tested on 25,600 fresh configurations drawn from the frozen base, using self-normalized importance weights to evaluate the candidate on those same samples. Relative energy candidate minus base: -7.436590389008069e-7 +/- 1.4266913471092124e-7 Ha/electron. Weight ESS fraction 0.9929965910944122 (does not account for serial correlation; the energy difference SEM does). This is a paired local comparison, not a QMBL score. Absolute candidate energy -0.019802280841033037 +/- 1.163131018454382e-6, same-sample baseline -0.019801537181994136 +/- 1.1693258117359703e-6.

Local JAX derivative checks passed on four random configurations with a nonzero random readout: max Laplacian difference 7.67e-11 in unit-cell coordinates, max logpsi difference 1.24e-12, exact signs for same-spin exchange and periodic translation. No official qualification claimed for the neural candidate.
