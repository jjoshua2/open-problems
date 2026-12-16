# CPU-optimized extended Slater–Jastrow–backflow wave function

> [!WARNING]
> The original 26-electron extended SJB and neural-backflow checkpoints both have a severe sampling failure under compression. Suspend use of their energy estimates pending investigation. [Evidence, equations and replay](neural/HEG2D-hierarchy).

Instance: HEG2D/square_26_P_13_13_50 (N_up=N_down=13, rs=50, square cell, Gamma). Code and checkpoint: Apache-2.0. Adapted from [patunz/qmbl-heg2d](https://github.com/patunz/qmbl-heg2d/tree/7ea9812f993ef36a26f9329a588ad6525f91a86e), specifically the rs=30 entry and its [checkpoint](https://github.com/patunz/qmbl-heg2d/raw/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints/square_26_P_13_13_30.npz). Credit to patunz and the Claude Code team for the original ansatz and checkpoint. We transfer to a different density, preserve the cusp, add spin- and charge-dependent reciprocal terms and a quadratic backflow-displacement Jastrow, and optimize using stochastic reconfiguration. The 51 stored numbers include two fixed cusp constraints, for 49 independent parameters.

## Reproduce the reported measurements

Run from research/heg2d-rs50. Python 3.13, NumPy 2.3.5, SciPy 1.17.0, Numba 0.65.1; JAX 0.9.0.1 for parity. Four CPU threads, no GPU.

```sh
python -m pip install -r requirements.txt
python evaluate.py --state final_state.npz --seed 9137053 --chains 64 --samples 1024 --burn 16000 --thin 30 --out finalscore
python evaluate.py --state final_state.npz --seed 27182819 --chains 48 --samples 1024 --burn 16000 --thin 30 --out finalscore2
python logpsi_parity.py --state final_state.npz --sample-file finalscore.npz
```

The two runs measured -0.019799976413385025 +/- 7.497254981574898e-7 and -0.019800995141485634 +/- 8.900702989261403e-7 Ha/electron. Pooled by sample count: -0.01980041301114243 +/- 5.736286111804211e-7 Ha/electron. Error bars are conservative blocking/independent-chain SEMs. They differ by 0.8754 combined standard deviations. No selection or postprocessing of evaluation configurations. The NPZ contains only floating-point parameter arrays (no pickles). The original run used a byte-equivalent uncompressed NPZ for its first seed; the second used the compressed checkpoint published here.

For the official verifier, from the root of this checkout use its documented CLI:

```sh
python /path/to/verifier/op_verify.py logpsi-check --instance-file research/heg2d-rs50/instance.json --state jax:research/heg2d-rs50/state_extended.py:build --params research/heg2d-rs50/final_state.npz --configs research/heg2d-rs50/configs.npz
python /path/to/verifier/op_verify.py score --instance-file research/heg2d-rs50/instance.json --state jax:research/heg2d-rs50/state_extended.py:build --params research/heg2d-rs50/final_state.npz --seed 23 --out score.json
```

The local parity test implements the verifier's logpsi-check comparison directly because the full verifier checkout and Flax were not available in the CPU container. It agrees to 3.13e-13 in log magnitude and zero phase difference on 24 configurations. Official independent remeasurement is requested, not claimed.

## Training notes

The pilot scaled the density-transferred correlations. Five refinement stages used 20, 3, 27, 33 and 21 completed stochastic-reconfiguration iterations (695.14 total wall seconds). The final state averages checkpoints 12–20 of the last stage, which used 40 chains, 640 samples per chain, thin 16, learning-rate scale 140, trust radius 0.045, regularizer 0.005 and seed 692285. train.py provides the extended SR optimizer with analytic derivatives; the earlier initialization/intermediate chain history is not included, so exact training-trajectory reproduction is not claimed. The frozen final state and evaluation are independently rerunnable.

Hardware: Intel Xeon Platinum 8573C, 4-CPU container allocation. Conservative total cost estimate <=1.4 CPU core-hours including the pilot, refinement, tests and local evaluation; 0 GPU-hours. Final scoring took 49.22 s and 36.00 s wall time. This is a variational candidate compared to the 1989 VMC baseline, not a claim of an exact ground state or superconductivity.
