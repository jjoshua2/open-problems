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
