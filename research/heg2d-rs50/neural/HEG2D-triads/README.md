# Phase correlations in the 26-electron square cell

**A correction with just twelve fitted numbers lowers the estimated energy without changing the neural network or the nodes.** This is a research experiment on HEG2D/square_26_P_13_13_50, with 13 electrons of each spin and periodic boundary conditions. The baseline is the later eight-shell spin-response state at each of two starting checkpoints, 310052 and 685120. The numbers here are paired changes within those checkpoints. PR #15 uses an earlier state, and no leaderboard score or improvement over that PR has been established here.

## Results

Each entry is the first energy minus the second in microhartrees per electron. Negative favors the first. Uncertainties are estimated standard errors. The first two columns reuse archived simulations. The final two use new simulations drawn from the full model. Only the full model has unit importance weights on the new draws.

| Change in µHa/e | Validation | Held out | Fresh | More spin exchanges |
|---|---:|---:|---:|---:|
| twelve minus joint | -0.340 ± 0.052 | -0.374 ± 0.037 | -0.383 ± 0.070 | -0.343 ± 0.056 |
| pair minus joint | -0.358 ± 0.194 | -0.370 ± 0.139 | -0.333 ± 0.173 | -0.371 ± 0.121 |
| compact minus joint | -0.747 ± 0.198 | -0.751 ± 0.167 | -0.746 ± 0.190 | -0.751 ± 0.128 |
| charge minus joint | -1.136 ± 0.280 | -1.174 ± 0.160 | -1.101 ± 0.210 | -1.193 ± 0.140 |
| all minus joint | -1.232 ± 0.298 | -1.379 ± 0.176 | -1.270 ± 0.235 | -1.534 ± 0.201 |
| charge minus pair | -0.779 ± 0.102 | -0.804 ± 0.072 | -0.768 ± 0.084 | -0.822 ± 0.084 |
| all minus charge | -0.095 ± 0.083 | -0.206 ± 0.075 | -0.169 ± 0.087 | -0.341 ± 0.082 |

The charge versus pair comparison is the clearest evidence for the mechanism. Both fits have the same 34 adjustable pair terms. All three momenta sum to zero, so the product retains a relative phase even when the whole system translates. A product of three density modes includes terms with repeated particle labels. Those lower-order terms are powers and constants already covered by the pair basis. Jointly refitting the pair coefficients in each arm controls for them. The comparison measures the benefit of allowing these features in the fit. It does not isolate a particular microscopic three-electron force.

A concrete term among the twelve couples (−5,−1), (1,0) and (4,1), with the square's rotations and reflections averaged. The first and third represent short wavelengths and the second spans the box. A change in their relative phases can change the wavefunction even when all three intensities are held fixed. This also explains why increasing the width of the neural network is unnecessary for this particular gain. Whether a larger network could recover the same effect remains open.

## Definition

Let y be fractional coordinates **before** the existing spin displacement X(y) and let s_i be +1 or −1. Define

    R_a(k) = sum_i s_i^a exp(2 pi i k·y_i) / sqrt(26)
    phi_new(X(y)) = phi_joint(X(y)) exp(C(y))

C is a linear combination of orbit averages of powers and real parts of R_a(k) R_b(l) R_c(−k−l). The spin exponents are either all zero or two ones and a zero. The basis preserves square symmetry, translations, spin inversion and exchange within each species. The multiplier is strictly positive. All retained nonzero wave vectors have squared integer length at most 32. Equal lengths with inequivalent square orbits are kept separate.

| Name | Coefficients | Contents |
|---|---:|---|
| joint | 0 | Frozen eight-shell spin-response baseline |
| twelve | 12 | Twelve charge triples selected by training force divided by its chain standard error |
| pair | 34 | 17 square orbits each for charge and spin powers |
| compact | 46 | Pair basis plus those twelve charge triples, fitted together |
| charge | 171 | Pair basis plus 137 charge triples |
| spin | 416 | Pair basis plus 382 mixed spin triples |
| all | 553 | All powers and triples |

Counts refer to coefficients in the correction. Some powers overlap existing parameters. The two base checkpoints share the same fitted correction within each arm. See terms.json for every coefficient. In each representative the three integer entries of each wave are the spin exponent and the two wave-vector components.

## Statistical design

Twelve training seeds contributed 115,200 configurations. Four validation seeds contributed 38,400. Four different archived seeds contributed 38,400 for testing. archive_sources.json includes the hashes. The archived test simulations were used in earlier spin-response work and are held out only for this correction. All six fits were fixed before validation. The focus on charge versus pair and the twelve-term model followed validation. No test or fresh-run data changed the coefficients. The additional spin-exchange run followed a mixing warning, with the wavefunctions still fixed. The estimates across arms share configurations. No multiple-comparison correction is applied.

On each archived trajectory, A is the Jacobian of X, M = A^−1 A^−T, h is the gradient of log absolute joint amplitude in y, and z = (M−I)h. Let D = 2 × 26 × L² with L = 50 sqrt(26 pi). Starting with the joint reference energy estimator, multiply weights by exp(2C) and add the following kinetic correction in Ha/e.

    (2 z·grad C + |A^−T grad C|²) / D

This follows by integrating the ordinary kinetic term by parts under the transformed measure. A second estimator subtracts (lap C + 2 h·grad C + 2 |grad C|² + grad C·grad log det A) / D. They agree in expectation. Both use the same integrated geometric correction for the underlying map. Neither is an independent verifier run. The paired estimator normalizes weights separately for each arm. The raw direct files store the spin-reference energy in column 0 and the full log weight relative to that spin reference in column 1. The raw column 0 mean is **not** an estimate of the new energy. Use the processed series.

fit_triads.py expands the normalized energy through second order in the coefficients. The solve adds 22 times the feature covariance and 0.14 times the diagonal of the kinetic gradient Gram matrix, in microhartrees per electron. It caps the standard deviation of C at 0.21. The Gram matrix uses one in twenty training configurations, with all configurations used for forces, covariance and residual curvature. The frozen fit is in models.npz and the pooled matrices are in moments.npz.

Each seed has 24 chains of 400 retained configurations. Standard errors take the maximum of chain influence, chain jackknife and block estimates with block lengths 20, 50, 100 and 200. When pooling seeds within a checkpoint and then pooling checkpoints equally, we use the larger of propagated uncertainty and empirical standard error between estimates. One run per checkpoint is available for the enhanced mixing check. The uncertainty does not cover possible residual sampling bias, other cell sizes or other densities.

## Direct sampling and checks

For each fresh chain we start from uniform positions. The first kernel uses six all-electron Gaussian proposals, one opposite-spin exchange, then six Gaussian proposals. Each step uses the spin-refit reference Metropolis rule. This symmetric sequence is reversible with respect to the reference. An outer Metropolis decision using the change in the full log weight, including log det A, targets the full model. We discarded 1,000 blocks and kept 400. The enhanced kernel uses five Gaussian proposals, eight exchanges, then five Gaussian proposals. It discards 1,000 blocks and retains every third block for 400 observations. The two protocols have different seeds and different work per retained observation.

The first four fresh seeds showed slow spin mixing. The maximum rank-normalized split R-hat of the lowest spin power reached 1.167 while energy reached 1.019. Using more exchanges and longer spacing between retained observations reduced those maxima to 1.0063 and 1.0057 across the two follow-up runs. The maximum for the lowest charge power also fell below 1.007. This comparison changes both the spacing and number of exchanges. It cannot attribute the gain in mixing to either alone.

In the enhanced runs the full state gave −0.01981055 ± 0.00000158 Ha/e for checkpoint 310052 and −0.01981061 ± 0.00000144 Ha/e for 685120. Their absolute difference is unresolved. The full-versus-joint and charge-versus-pair differences favored the correction in each half of each enhanced seed and after removing any one chain. For the full change the second kinetic estimator gave −1.461 ± 0.302 µHa/e. These two estimators share samples. Direct sampling used the full model throughout, with the controls measured by reweighting.

The twelve checkpoints passed same-spin exchange, wrapping and amplitude comparisons against the forward map. JAX gradients and Laplacians of the new terms agreed with analytic derivatives. See parity.json. These checks do not replace an independent end-to-end verifier. The new term only affects magnitude. A next experiment that could change the nodes would couple the same phase-sensitive modes to the coordinate displacement, with the current amplitude-only model as a control.

## Using the files

- The states directory contains a standalone JAX state.py and 12 checkpoints, six for each base. Use the adapter and checkpoint together, with JAX double precision enabled. The adapter accepts the same instance dictionary as the joint state. Load weights with dict(numpy.load(path, allow_pickle=False)). Use the returned function from build(instance) on the weights and a batch of physical coordinates. The correction is evaluated after inverting the frozen spin map.
- Run `python replay_all.py` in the unpacked directory with NumPy and SciPy on Linux. It checks hashes and reproduces all four result files in a temporary directory, without a repository checkout. The cache and direct subdirectories contain the sufficient series. The latter also contains the six new raw trajectories.
- To regenerate the physical calculations, overlay these files on a disposable copy of [the neural research directory](https://github.com/jjoshua2/open-problems/tree/5156fcc99c55a73605f0ea5ea6c4143069ee5775/research/heg2d-rs50/neural). This supplies the prior wavefunction, geometry and sampler modules. Use Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Numba 0.68.1, llvmlite 0.50.0 and JAX CPU 0.12.1. For archived refitting only, restore the earlier mode-results trajectories matching archive_sources.json. Those large pre-existing files are not included. New CPU runs need not give bitwise identical trajectories. The packaged direct samples and frozen models can be evaluated without those trajectories.

```sh
source ./env.sh
python check_triads.py
python -c 'from direct_energy import direct; [direct(s) for s in [642817,642818,642819,642820,642831,642832]]'
python summarize_direct.py
python summarize_mixed.py
```

To draw replacement samples in a disposable copy, run sample_direct.py and sample_mixed.py before direct_energy processing. To redo the fit from the older archived inputs use the following sequence. The frozen archive should be kept separately.

```sh
source ./env.sh
for group in train valid test
do
  python reference.py "$group"
done
python triads.py run
python fit_triads.py run
python export_triads.py
python evaluate_triads.py valid
python evaluate_triads.py test local
python replay_triads.py valid
python replay_triads.py test local
```

New code is provided under Apache-2.0. The exported adapter extends the existing Apache-2.0 joint state. See the linked parent research tree for prior implementation credits, including the HEG2D basis adapted from patunz/qmbl-heg2d.
