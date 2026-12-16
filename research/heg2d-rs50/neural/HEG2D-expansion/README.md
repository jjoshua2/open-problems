# Eight more square electron-gas cases

> [!WARNING]
> I withdraw the seven-candidate recommendation below. Six of seven apparent wins failed a compression check. Only 74 at rₛ = 30 passed that screen, and it still needs independent validation. Hold the drafts. [Evidence, equations and replay](../HEG2D-hierarchy).

**Start with 58 and 74 electrons at rₛ = 30.** Seven of eight cases cleared the published variational energies in two separate sets of chains. The largest margins came from the first two, and the 90-electron state used no fitting at the target size. Split R̂ remained elevated for 113 and both 114 cases. These are research estimates. No case here has completed the two official scoring runs. The 74-electron case at rₛ = 50 in [the earlier study](../HEG2D-transfer) is a separate instance.

![Estimated difference from each variational target](margins.png)

## Direct measurements

Energies are in µHa per electron. The margin is the published target minus our direct estimate, so positive is better. Here R̂ monitors sampling consistency across chains. These are the extended Slater–Jastrow–backflow (SJB) states alone. Each row uses the lowest unflagged variational energy in the corresponding [catalog snapshot](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/1299dcb4607cbada56906d76434e565a8aa317b2/data/HEG2D), as checked against the verifier. Projected energies belong to a different comparison.

| N↑ + N↓ | rₛ | Target | Candidate | Margin | Split R̂ | Model directory under models/ |
|---|---:|---:|---:|---:|---:|---|
| 29 + 29 | 30 | -31654.50 ± 3.00 | -31880.88 ± 1.82 | +226.38 ± 3.51 | 1.006 | `58_P_29_29_30` |
| 37 + 37 | 30 | -31662.00 ± 4.00 | -31857.46 ± 2.09 | +195.46 ± 4.51 | 1.008 | `74_P_37_37_30` |
| 45 + 45 | 30 | -31737.30 ± 0.20 | -31797.86 ± 3.02 | +60.56 ± 3.03 | 1.010 | `90_P_45_45_30_near` |
| 57 + 57 | 30 | -31646.50 ± 4.00 | -31775.46 ± 3.57 | +128.96 ± 5.36 | 1.014 | `114_P_57_57_30_tune` |
| 57 + 0 | 75 | -13427.50 ± 0.50 | -13471.18 ± 0.52 | +43.68 ± 0.72 | 1.009 | `57_P_57_0_75` |
| 69 + 0 | 75 | -13430.50 ± 0.50 | -13459.25 ± 0.61 | +28.75 ± 0.79 | 1.008 | `69_P_69_0_75` |
| 113 + 0 | 75 | -13424.50 ± 0.50 | -13443.06 ± 0.74 | +18.56 ± 0.89 | 1.017 | `113_P_113_0_75_adapt` |
| 57 + 57 | 50 | -19648.00 ± 2.00 | -19506.11 ± 3.03 | -141.89 ± 3.63 | 1.039 | `114_P_57_57_50_fit` |

The initial screen used 32 independent uniform starts, 2,400 warm-up moves and 160 stored draws per chain. We stored every 32nd move, with an additional unlike-spin exchange proposal every four moves where applicable. All eight rows above use separate 640-draw repeats with different seeds and starts. The choices of model and follow-up runs were exploratory. For the initial results on 58, 74 and 90 the respective margins were +227.12 ± 4.62, +196.94 ± 5.38 and +72.03 ± 5.92.

We use the largest standard error across batches of 10, 20, 40, … draws through a full chain, and add the reference uncertainty in quadrature. R̂ is the larger of the rank-normalized and folded split diagnostics for local energy. The errors exclude model selection and possible bias from incomplete mixing. Values above 1.01 warrant longer sampling. The saved [report](metrics/report.json) includes seeds, hashes, acceptance, energy halves and every failed transfer.

## Which equations transferred?

A square cell has side length $L=r_s\sqrt{\pi N}$. To reuse the radial function of a donor with $N_0$ electrons at the same separation in units of $r_s$, evaluate it at

$$
t_0=t\sqrt{N/N_0},\qquad t=2r/L.
$$

Extend the donor by zero beyond its cutoff and refit its polynomial representation with the exact two-dimensional parallel and antiparallel cusp slopes. This projection uses no target energies. The simple initial rule multiplies charge and spin plane-wave coefficients by $(N_0/N)^{1/4}$ and the fractional-coordinate motion-squared coefficient by $N/N_0$ at fixed density. These exponents are hypotheses for initialization. They do not ensure size transfer.

- **57 and 69 polarized, 58 and 74 balanced.** Start at 37 polarized (rₛ = 75) or 42 balanced (rₛ = 30). Take 16 stochastic reconfiguration steps with 16 chains and average the last six measured parameter vectors.
- **90 balanced.** Transferring from 42 missed by 17.29 ± 7.45. Transferring the newly trained 74 model instead cleared by 72.03 ± 5.92 on the first screen, with zero optimization steps at 90. The donor changed both size and training history. This does not isolate the cause.
- **114 at rₛ = 30.** The same transfer from 74 that succeeded at 90 missed here by 30.70 ± 10.38 initially and 22.41 ± 6.06 on repeat. We then ran 16 target steps with 12 chains and averaged the last four measured vectors. The table reports this refit.
- **113 at rₛ = 75 and 114 at rₛ = 50.** The first transfers from 37 and 58 had severe trapping (R̂ of 1.26 and 2.06). We retained these as failure diagnostics. Their energies and reweighted layer estimates are unreliable. A second initialization matched the combined low-frequency pair interaction, setting the motion-squared coefficient to zero. It still missed by 46.96 ± 3.85 and 269.54 ± 8.51. A 16-step target fit then yielded +18.41 ± 1.44 and −148.33 ± 5.85. Switching the 114 donor to 74 at the same density with zero motion-squared coefficient also missed by 269.88 ± 8.22.
- **114 at rₛ = 50 across densities.** Start from our 74 model at rₛ = 30. Scale the pair Jastrow, reciprocal terms and motion-squared amplitude by $\sqrt{50/30}$ before the size transform, keeping dimensionless backflow unchanged and enforcing the new cusp. This missed by 138.18 ± 7.65 before optimization. The last row uses a further 48 steps, averaging the last ten measured vectors. The different training budgets make this an exploratory comparison. The 48-step candidate missed by 122.57 ± 5.60 on the initial screen and 141.89 ± 3.63 on repeat. The two energy estimates disagree by 3.20 combined sampling errors with visible drift, so neither establishes a converged energy.

For the low-frequency initialization in [spectral.py](spectral.py), let $f$ be the Fourier coefficient of the radial pair function in the unit cell, $p$ the explicit plane-wave term and $a=N_0/N$. For charge and spin channels we tried

$$
p'_c=a^{1/4}(p_c+f_c)-f'_c,\qquad
p'_s=a(p_s+f_s)-f'_s.
$$

Here $f_c$ and $f_s$ are half the sum and half the difference of the two spin-pair coefficients. For full polarization only the combined parallel channel is observable. The switch to zero motion-squared amplitude was simultaneous, so the individual contributions remain unresolved.

## Frozen correction

We also applied the [26-electron displacement and amplitude correction](../HEG2D-transfer) to the full SJB wavefunction. The Gaussian rates scale by $N/26$, the amplitude by $\sqrt{r_s/50}$ and the squared displacement inside it by $N/26$. The total step is split into eight parts through 74 electrons and twelve above. We used the change-of-variables Jacobian and integrated kinetic energy on every second or fourth draw, respectively. The paired difference is corrected minus base. Negative favors the correction.

| N | rₛ | Change (µHa/e) | Relative weight ESS |
|---:|---:|---:|---:|
| 58 | 30 | -7.54 ± 3.79 | 0.331 |
| 74 | 30 | -11.81 ± 5.56 | 0.230 |
| 90 | 30 | -26.73 ± 19.45 | 0.131 |
| 114 | 30 | -13.14 ± 10.19 | 0.132 |
| 57 | 75 | -2.82 ± 0.67 | 0.336 |
| 69 | 75 | -5.10 ± 1.45 | 0.231 |
| 113 | 75 | -2.91 ± 1.71 | 0.135 |
| 114 | 50 | -29.33 ± 8.41 | 0.138 |

These paired estimates use the original short runs. Relative weight ESS is $1/(m\sum_i w_i^2)$ for normalized weights and $m$ configurations. It ignores serial correlation. The error uses the larger of a batch estimate for the linearized difference and a delete-one-chain jackknife. Low overlap can bias the ratio. The direct margins above exclude this correction. The best next comparison is a direct, independently sampled layer run, especially on 57 polarized.

## Replay and official scoring

From this directory, Python with NumPy and SciPy suffices to recompute the summaries from the stored series and verify the parameter hashes. The chart also uses Matplotlib.

```bash
sha256sum -c --quiet SHA256SUMS
python report.py
python plot.py
```

For scoring, use an environment with the dependencies of [verifier v1.12](https://github.com/quantum-many-body-leaderboard/verifier/tree/922cbd9e751712b2247d7328967ea5c1f32ec582). Choose the exact model directory in the table. The wrapper requests both measurements, including the second sampler, and asks the verifier to combine them. It writes under scores/ locally and does not submit. Full scoring can take hours or longer.

```bash
export VERIFIER=/path/to/verifier
export PYTHONPATH="$VERIFIER:${PYTHONPATH:-}" JAX_ENABLE_X64=1
bash score.sh 58_P_29_29_30 base
bash score.sh 74_P_37_37_30 base
```

The base adapter is [state_ext_lean.py](state_ext_lean.py). For the much more expensive corrected adapter choose `layer`. Each listed base passed the unmodified verifier's logpsi-check on eight configurations. [check.py](check.py) compares the bare local energy from the verifier's Hessian routine with the independent Numba calculation on eight configurations per variant. It checks the inverse layered log amplitude, periodicity and same-spin exchange against the forward map. The corrected 58-electron state also passed logpsi-check on the eight forward images. These are implementation checks only.

## Preparing an entry

From the clean Git checkout in this directory, run `python drafts.py /path/to/empty-directory` to generate local [Open Problems](https://github.com/quantum-many-body-leaderboard/open-problems/tree/7641b78110e6a464fd22f9820d1a7557e5e1399e) draft folders for positive initial margins that also clear two combined standard errors on repeat. This writes entrant measurements, parameter hashes, pinned URLs, AI attribution, logs and metadata. It does not post or modify the leaderboard. The CPU-only environment did not meter core-hours per case. Review the chain diagnostics and attribution before submitting. The leaderboard runs its own measurements.

## Regenerate from scratch

Use a disposable copy with Bash, a C++ compiler, Numba, NumPy 2, SciPy and the verifier available as above. We used CPU JAX 0.8.3 with x64 and Flax 0.12.6. Monte Carlo trajectories can change with hardware or builds. Start with empty models/ and metrics/ directories in this copy, retaining seeds/ and instances/. The scripts produce intermediate coordinate caches locally.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export NUMBA_NUM_THREADS=4 JAX_PLATFORMS=cpu
mkdir -p models metrics
g++ -O3 -march=native -ffast-math -fPIC -shared radial.cpp gridn.cpp -o radial.so
bash batch.sh
bash sample.sh 58_P_29_29_30 57_P_57_0_75 74_P_37_37_30 69_P_69_0_75
bash large.sh
python layers.py $(cat ids.txt)
python check.py $(cat ids.txt)
bash near.sh
bash near.sh 114_P_57_57_30_near
bash adapt.sh 114_P_57_57_30_tune
bash close.sh
for s in 113_P_113_0_75 114_P_57_57_50; do
    bash spectral.sh "${s}_spectral"
    bash adapt.sh "${s}_adapt"
done
bash density.sh
bash adapt.sh 114_P_57_57_50_fit
for s in 58_P_29_29_30 74_P_37_37_30 90_P_45_45_30_near 114_P_57_57_30_near 114_P_57_57_30_tune 114_P_57_57_50_fit 57_P_57_0_75 69_P_69_0_75 113_P_113_0_75_adapt; do
    python confirm.py "$s"
done
bash parity.sh 58_P_29_29_30 57_P_57_0_75 74_P_37_37_30 69_P_69_0_75 90_P_45_45_30_near 114_P_57_57_30_near 114_P_57_57_30_tune 114_P_57_57_50_adapt 113_P_113_0_75_adapt 114_P_57_57_50_close 114_P_57_57_50_density 114_P_57_57_50_fit
bash layer_parity.sh
python report.py --write
python plot.py
```

The 42-electron seed u30 comes from [patunz/qmbl-heg2d](https://github.com/patunz/qmbl-heg2d/blob/7ea9812f993ef36a26f9329a588ad6525f91a86e/checkpoints/square_42_P_21_21_30.npz). The p75, u50 and bal74 seeds are the 37-electron SJB training state, 58-electron final state and 74-electron parameter file from [the extended SJB implementation](https://github.com/jjoshua2/open-problems/tree/721d64cbb833317e24d11cc24c0058c878fa7cd6/qmbl-heg2d-sjb), which also supplies the core CPU, JAX and training routines. Code and generated model checkpoints are under the [Apache 2.0 license](../../LICENSE).
