# Independent BCC54 verification and triangular-crystal tests

[Methods and equations](method.md) · [CPU replay](replay.sh) · [Previous native result](../follow/README.md)

## BCC54 verification

Frozen state from [fits1](../release/data/fits1.json) and [refine](../follow/data/refine.json), 27 + 27, $r_s=90$, Gamma, spin zero and total momentum zero. All numbers in µHa/e with one chain jackknife SE.

| Calculation | Energy |
|---|---:|
| [Earlier native, 48 chains](../follow/data/confirmed.json) | −8466.777 ± .175 |
| [Fresh native, 16 chains](../follow/data/checkRefine.json) | −8467.009 ± .339 |
| [Independent A](data/oraclehold.json) | −8466.812 ± .356 |
| [Independent B](data/oraclerepeat.json) | −8466.936 ± .496 |
| **[Independent A+B, 96 chains](data/oraclehold-repeat.json)** | **−8466.874 ± .304** |
| A+B without variance reduction | −8465.964 ± .836 |

The independent estimate differs from the earlier native estimate by −.097 ± .351. It uses its own determinants, coordinate derivatives, spin and translation integration rules, sampler, Ewald splitting and chain analysis. The kinetic estimate uses gradients at the two translated endpoints. Neither sample generation nor measurement calls the native code. [Autograd trace tests](data/oracleChecks.json) against the native code give a maximum local kinetic discrepancy below $4\times10^{-12}$ on two additional derivative checks of opposite signs. The Hamiltonian, frozen parameters and wavefunction definition are shared. The triplet cusp limitation of this trial remains.

[Control coefficients](data/control3.json) were trained on 48 disjoint calibration chains. The 96 test chains each used 2400 warmup steps and 2048 measurements spaced five steps apart. The controlled difference between step sizes .128 and .148 was .69 ± .58, start split .34 ± .62, half-run split −.27 ± .57. The zero-integral check was .91 ± .74. Signed weight ESS fraction .807 and maximum relative magnitude 27.2. Every chain visited both coloring extrema. The controlled influence variance was 3574 (µHa/e)² and autocorrelation factor 4.64 saves, about 8.2 effective samples/s. Raw and controlled estimates share the same draws. A+B took 5197 s wall time using 12 single-thread workers, plus 615 s calibration. The sum of worker peak RSS upper bounds was 7.4 GiB excluding the parent, including shared pages repeatedly.

## Reproducing the checks

From the research root, use isolated work directories for separate replays. Linux, Python 3, NumPy, SciPy, CPU PyTorch, OpenBLAS and g++ with OpenMP are needed. Use float64. The Torch worker code uses fork on Linux, with one intra-op and one inter-op thread per worker and CUDA hidden. From a clean checkout run the following stages sequentially.

```bash
export OMP_NUM_THREADS=16 OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE CUDA_VISIBLE_DEVICES=''
bash day/replay.sh oracle
bash day/replay.sh build
bash day/replay.sh banks
bash day/replay.sh audits
bash day/replay.sh balance
bash day/replay.sh recheck
```

The independent oracle needs only the two frozen input parameter files and its own Python modules. To repeat the separate native check run `bash follow/replay.sh verify`. The banks stage regenerates the older configurations used only by diagnostic and training scripts. Use a clean scratch directory or the original bank set because existing names are reused. No submission tooling is involved.

## Kinetic audit on the original triangular singlet

[Fresh equilibrium tests](data/equilibrium.json) combined two HMC step sizes and one long MALA run, each with 16 chains. All have the same parameters. The errors use a separate delete-chain jackknife within each run. For both final twists this gives 44,032 measurements after warmup.

| 128/32 | Energy | HMC minus MALA | Signed kinetic balance | Regularized pinned balance |
|---|---:|---:|---:|---:|
| 10 | −30035.957 ± .444 | −.189 ± .971 | 1.23 ± 3.61 | .05 ± 1.83 |
| 11 | −30036.133 ± .370 | −.187 ± .752 | −1.63 ± 3.73 | −1.52 ± 1.97 |

The original [short 10](data/audithung10.json), [short 11](data/audithung11.json) and [extended 11](data/auditextended224_11.json) samples were kept separate. The extended 11 discrepancy survived regularization at 2.96 SE. Coordinate finite differences at both ordinary points and the largest absolute pinned residual in each bank agree within .000001 µHa/e. The discrepancy did not recur on larger new samples with either sampler. The data support using the new estimates. They cannot identify the cause of a single older fluctuation. One new HMC run at 11 still has a 2.33 SE time split. See [methods](method.md) for the separate frozen-start failure on the polarized control.

## Triangular density fits at 32

The [pilot](data/pilot.json) fits 95 coefficients at N = 64 from 16 × 192 older snapshots. Its interpolation law is fixed in [densities.py](densities.py). Both final 128 twists use that same law. Larger fits use separate training chains for each cell. They include every quadratic wave in the selected disk and all cubic couplings to the first Bragg star with both other waves in that disk. This is a finite basis. The per-cell mesh has 95 parameters at 64 and 883 at 128. The [scalar energy identity and node tests](method.md) distinguish paired gains, surrogate predictions and new direct energies.

Continue from recheck with the following commands. The original failed polarized bank is deliberately regenerated for diagnosis in direct and excluded. Only replacement produces the valid 11 training bank. The archived invalid preliminary score is retained for provenance and excluded from replay and conclusions.

```bash
for stage in direct replacement fresh joint secondfit check2 bridges results; do
  bash day/replay.sh "$stage" || break
done
```

Run the stages sequentially under the 16-thread cap. Per-run JSON records contain seeds, fit identifiers, weights, kinetic diagnostics, per-chain estimates, lag and split checks, seconds and peak KiB. Parameter files contain the exact basis names and weights. The raw NPZ files are regenerated under work/day. Reuse files only if their names and parameters match a clean replay. The direct tests condition on previously fitted coefficients.
