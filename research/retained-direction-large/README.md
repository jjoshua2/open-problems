# Retained directions on two frustrated magnets and two Hubbard cells

The candidate directories contain the actual frozen states, independent JAX configurations and a C interface. They are research files. No competition branch is modified here. See [the research index](https://github.com/jjoshua2/open-problems/tree/research-index) for subsequent verification and entry status.

## Run a frozen state

Use a clean copy of this directory. Python 3.12.16, an x86-64 CPU with GCC, NumPy, SciPy, JAX with x64 enabled and the pinned verifier environment were used. `bootstrap.py` checks all 30 source and checkpoint blobs against [the manifest](inputs.json). Supply a local clone with objects reachable under the listed SHAs if raw GitHub downloads are unavailable. The only compiled code comes from the listed sources.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=9 JAX_ENABLE_X64=true
python bootstrap.py
bash build_host.sh 64
bash build_host.sh 96
```

The standalone JAX entry point in each directory is `model.py:build`, with `weights.npz`. Each host build checks all frozen digests, exchange neighborhoods, amplitudes and the local energy against a fresh JAX pass. The C adapter uses `state.dat`. For a full research pair set V to the absolute path of the [2.7.1 verifier](https://github.com/jjoshua2/verifier/tree/26ecd95d430f5f2b24f21cb1c4c84410a74cd510) with its Hamiltonian data, use an absolute new destination for each, and never pool a replay with previous results.

```sh
export V=$(python "$INDEX/verify.py" --full --path)
bash pair64.sh "$PWD/pair64"
bash pair96.sh "$PWD/pair96"
```

Check the actual revision before calling it a replay. These are standard production pairs with 4096 corrected determinant-guided sweeps plus 16 ordinary sweeps, compact exchange batches, passive diagnostics, PT first and plain second. They do not use the exploratory bridge or reweighting. The reference configurations are amplitude tests only. The C library is compiled locally and its digest can vary across machines.

## Repeat optimization

Run `bash reproduce.sh` in another **fresh** copy. The optional first argument is a clone with the pinned objects. Use one BLAS thread. The original optimizer used NumPy 2.5.5, while the JAX checks used 2.5.3. Compiler and floating point differences can affect Markov trajectories. Use the archived weights for comparing evaluators. All scripts use paths relative to the working directory. Individual samplers create their own .npz files in sp/ and hu/. Never mix these with previous data.

1. [Spin basis](sp/add_bonds.py) augments the signed polynomial's original sampler. [Hubbard basis](hu/draw_hub.py) calls the original paired-backflow response code. Both check the parent action. Each fit sees one seed.
2. [Projection](project.py) centers and whitens features, uses an overlap eigenvalue cutoff of 0.002 of the maximum, and updates the energy by solving a two- or three-vector Ritz problem. The two arms use identical samples, matrices, regularizers, iteration counts and initial vectors. Only the third vector changes. QR handles near-convergence. The regularization in total energy units is 0.1 for spin and 0.5 for Hubbard. The reported test energies do not include this penalty.
3. [Direct sampling](sp/add_trial.py) tests the fitted state. [Bridge](sp/add_bridge.py) and [half step](sp/add_half.py) sample positive densities and return the actions of every basis vector including the parent. [Assessment](assess.py) compares the two arms and the parent on common draws. [Controls](diagnostic.py) include global-only and bond-contrast-only fits on the training seed and estimates of the total residual norm squared. These variances are sampled.
4. [Hubbard follow-up](hu/gradient.py) screens diagonal observables on 15901 and 15902. [Exact connected actions](hu/response.cpp) and [the diagonal fit](diagonal.py) test a new 10-dimensional filter and a single-channel control on fresh 15911 and 15912. These comparisons are paired screens. Their scale is far below the parent energy error.
5. [Summary](summarize.py) averages equal-budget independent estimates with quadrature SE divided by two. [Export](freeze.py) and [parity](parity.py) construct the two final JAX and C implementations. `check_frozen.py` reproduces the fresh comparison without the training traces.

### Accuracy notes

Shuriken's original exploratory sampler lost absolute precision on a near-canceling configuration. The archived screen stays unchanged. Its worst discrepancy was about 5.35e−7/site at an importance weight of 4.97e−8. The log of the failed original check, an intermediate guard and the final comparison are preserved. The corrected evaluators use the same fitted coefficients. Above R = 1000, where R is the sum of squared off-diagonal host bond terms, they interpolate signed amplitudes at larger opposite rank-one shifts. A determinant minor is affine along this line and applying the same fixed linear spin operators preserves that property. The reference energy check uses **all** connected configurations on each of the same 48 rows, including the originally failing one. It compares two fresh implementations at the original 1e−7/site tolerance. The historical trace mismatch is recorded separately in `candidate96/parity.json`. The new result does not retroactively qualify the old screen.

### Interpreting changes

Negative changes favor the new state. The sampled ratio uses X equal to trial amplitude divided by the square root of the sampling density up to a common factor, and Y for its Hamiltonian image with the same scaling. Use the ratio of the sums of XY and X². For the parent-sampled Hubbard check the paired estimate uses Hermiticity to replace the linear cross term by twice the parent local energy times the amplitude change. The direct ratio is reported alongside it. Chain jackknife errors keep the numerator, denominator, both arms and the parent together. They do not include fit selection or any unsampled sector. The matched controls are correlated. Do not add their improvements.

## Exported Hubbard screens

[U = 8](hu/filter8/) and [U = 4](hu/filter4/) contain independent copies of the pinned host source with `filter_state.py:build` and two alternative parameter files. `freeH_half.npz` gives the isolated empty-site channel. `history_half.npz` gives the full ten-channel half step. Use each file only with its own cell. These are exploratory checkpoints.

[The check](hu/check_filter.py) applies the exported functions on 16 held-out configurations per trial, including the four largest absolute deviations selected from the two sets of local energies. It enumerates all allowed nearest-neighbor moves with the occupation parity between orbital indices and compares the resulting local energies to the C++ projected actions. The largest mismatch across the four checks is below 3e−11/site. The filter only rescales amplitudes. No sampling change or modification of an entry is required to test it.

See [all estimates](screen.json), [U = 8 controls](diag-8.json) and [U = 4 controls](diag-4.json). The two seeds in these files are new after model selection. The most promising paired estimates are much smaller than the errors on the submitted energies. Use the reset and single-channel controls before carrying a retained direction to another Hubbard cell.
