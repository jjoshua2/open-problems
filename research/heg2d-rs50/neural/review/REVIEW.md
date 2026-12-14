# Independent review: fixed-feature neural backflow

Reviewed code: `jjoshua2/open-problems` at `685b1dc3422351e9e7f32d1f2fe10f9f5c8bec30`, under `research/heg2d-rs50/neural`. Review date: December 14, 2026. This was a read-only review plus a small NumPy coalescence probe; no state was optimized or modified.

## Assessment

No blocking error was found in the added backflow coordinate derivatives, determinant kinetic chain rule, or bridge comparison estimator. The completed refinement's actual derivative reports pass, independently of its green workflow status. Proceeding to the independent public verifier is reasonable. Qualification and statistical improvement must still be assessed from its completed scorecards.

Two qualifications matter: the original backflow prevents a blanket claim of an exactly enforced full-wavefunction cusp; and the original workflow could hide errors inside pipelines. Neither establishes an invalid measured variational energy. The former is inherited from the frozen reference, and the actual completed checks passed despite the latter.

## Findings and evidence

### 1. Specify that the fixed cusp coefficients belong to the pair Jastrow

The frozen `refine_frozen.npz` has SHA256 `b904823ed752ad879100fee12b8fe8d12892edb3d2257fb0843af34793a40236`. Its scalar pair-Jastrow slopes are `[1/3, 1]` inverse bohr. However, the original polynomial backflow has radial derivative at coincidence

```
eta_prime(0) = 2 * (3 * ec[:, 0] - ec[:, 1])
            = [36.964712077652266, -7.913701242025393]
```

in fractional-cell units. A nonzero same-spin value adds a term proportional to `r * displacement` to the relative backflow coordinates. The determinant therefore can contribute its own linear radial term after its required same-spin linear zero is factored out. Fixing the scalar Jastrow slope alone does not enforce the full wavefunction's same-spin cusp.

`probe_same_spin_cusp.py` independently implements the frozen model equations using NumPy. It fixes a reproducible surrounding configuration, moves electrons 0 and 1 symmetrically about their midpoint, and fits `log(abs(Psi)) - log(r)` over small positive separations. In four directions, the neural reference slopes are about 0.4187–0.4607 inverse bohr; the pilot backflow slopes are about 0.4566–0.4646. Halving the fitting separations preserves the conclusion. Full inputs, hashes, fitting method, and numbers are in `cusp-probe.json`.

These values diagnose an inherited local cusp limitation, not the energy bias or the size of any possible optimization gain. The added periodic `bf_features.py` displacement is smooth at coincidence; it does not independently introduce a new radial absolute-value singularity. A future cusp-constrained optimization would be a different experiment and should not alter the currently frozen candidate. Describe the present state as having fixed pair-Jastrow cusp coefficients.

### 2. Make workflow pipelines fail when their Python command fails

The reviewed workflow pipes its training and derivative checks through `tee`. The actual run log confirms `shell: /usr/bin/bash -e {0}`, which does not enable `pipefail`. A failed Python process could therefore be hidden by successful `tee` and later commands.

The remedy is explicit `shell: bash` (GitHub's bash wrapper includes `-o pipefail`) or `set -euo pipefail` in these steps. Root has reported applying explicit bash to the refinement and new verification workflow. No scientific rerun is warranted solely for the old wrapper: this completed run's actual final derivative reports all pass, with maximum energy error `5.620504062164855e-16` Ha/electron, parameter-gradient error `6.991740519879386e-12`, and log-amplitude error `4.549693954913892e-13`. All sign, exchange, periodicity, and zero-readout checks are true.

Evidence: [refinement job 152015098736](https://github.com/jjoshua2/open-problems/actions/runs/49391063228/job/152015098736).

### 3. Report checkpoint iteration semantics accurately

`train_backflow.py` saves each state before its SR update. Consequently, checkpoints 16–23 contain the states after 16–23 updates, and the 24th computed update is not saved or averaged. The fixed eight-checkpoint average is reproducible and independent of the evaluation seed; there is no selection of a minimum-energy batch. The issue is a discarded final update and potentially imprecise wording, not an invalid average. Future training can save a clearly named post-loop state without changing historical files.

## Mathematical review

- **Feature derivatives:** `bf_features.py` includes both particles' coordinate derivatives in descriptor and vector Laplacians, the second derivative of tanh, and both product-rule cross terms when environment gates multiply vector channels.
- **Kinetic energy:** `nodebase.py` computes the full determinant Hessian contraction with `J @ J.T`, plus the coordinate-map Laplacian term. It computes the original Jastrow before adding the new displacement, matching `state_backflow.py`. `train_backflow.py` adds the frozen neural Jastrow's Laplacian and all gradient cross terms.
- **Symmetries:** descriptors use pair differences, scalar square-symmetric periodic distances, and shared spin-resolved weights. Vector features transform with coordinate reflections/interchanges. Same-spin relabeling permutes determinant rows, translations preserve the wavefunction's zero-total-momentum structure, and periodic shifts preserve the feature values. The observed sign/periodicity tests support this structural argument.
- **Bridge comparison:** the target mixture is proportional to the sum of the two unnormalized probability densities. Bounded posterior fractions are normalized by their sample means. The difference influence series is `w1 * (E1 - mean1) - w0 * (E0 - mean0)`, which correctly includes normalization uncertainty to first order. Independent-chain and blocked estimates operate on that paired series. The reported weight ESS fractions describe overlap, not Markov-chain effective sample counts. These SEMs remain finite-sample estimates; the local helper provides neither an independent convergence certificate nor the public verifier's diagnostics.

## Reproduction

From the pinned branch's neural directory, with this review folder available:

```sh
python /path/to/audit-review/probe_same_spin_cusp.py \
  --state refine_frozen.npz \
  --coefficients backflow_coefficients.json \
  --out cusp-probe.json
```

The probe requires only NumPy and finishes without training, Markov-chain sampling, or a GPU. It reports directional local limits; it is deliberately not a claim that an improved variational state has been constructed.
