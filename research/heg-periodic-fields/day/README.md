# Independent BCC54 verification and triangular-crystal tests

[Main results and caveats](findings.md) · [Density scan](scan.md) · [Repeat commands](handoff.md)

[Methods and equations](method.md) · [CPU replay](replay.sh) · [Previous native result](../follow/README.md)

The [fresh capped gas](data/capFinal.json) at 128/30 saves 2.689 ± .276 µHa/e relative to the tested polarized crystal, with a blocked SE up to .336. The [full analysis](findings.md) distinguishes this polarized result from the remaining singlet gap and records the rejected fourth-fit chains.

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

The [pilot](data/pilot.json) fits 95 coefficients at N = 64 from 16 × 192 older snapshots. Its interpolation law is fixed in [densities.py](densities.py). Both final 128 twists use that same law. Larger fits use separate training chains for each cell. They include every quadratic wave in the selected disk and all cubic couplings to the first Bragg star with both other waves in that disk. This is a finite basis. The per-cell mesh has 95 parameters at 64 and 882 at 128. The [scalar energy identity and node tests](method.md) distinguish paired gains, surrogate predictions and new direct energies.

Continue from recheck with the following commands. The original failed polarized bank is deliberately regenerated for diagnosis in direct and excluded. Only replacement produces the valid 11 training bank. The archived invalid preliminary score is retained for provenance and excluded from replay and conclusions.

```bash
for stage in direct replacement fresh joint secondfit check2 bridges results; do
  bash day/replay.sh "$stage" || break
done
```

Run the stages sequentially under the 16-thread cap. Per-run JSON records contain seeds, fit identifiers, weights, kinetic diagnostics, per-chain estimates, lag and split checks, seconds and peak KiB. Parameter files contain the exact basis names and weights. The raw NPZ files are regenerated under work/day. Replaying a measurement stage now regenerates each requested direct bank even if the name exists. Use fresh scratch for independent work. The two deliberate failures and prerequisite imports have separate guards. The direct tests condition on previously fitted coefficients.

## What transferred

The [independent BCC estimate versus the original pair of references](data/comparison.json) gives gain 15.925 ± .619, remaining −3.925 ± .408 µHa/e and closure 132.71 ± 4.20%. The joint covariance retains both occurrences of each reference in the ratio. The references predate the density refit.

**Direct energies**, µHa/e. The 64 pilots, both 128 twists and both sectors have separate [diagnostics and contrasts](data/comparison.json). The two training paths on the last two rows are alternatives starting from the original parent.

| N / final twist | Projected stripe | Polarized crystal | Normalized winding |
|---|---:|---:|---:|
| 64 / 10, density refit | −30061.91 ± .32 | −30070.90 ± .38 | −30063.51 ± .51 |
| 128 / 10, density refit | −30040.62 ± .42 | −30055.63 ± .46 | −30051.97 ± .38 |
| 128 / 11, density refit | −30041.04 ± .61 | −30055.15 ± .38 | −30052.48 ± .48 |
| 128 / equal, density refit | −30040.83 ± .37 | −30055.39 ± .30 | −30052.22 ± .31 |
| 64 / 10, joint fit | −30061.56 ± .65 | −30072.01 ± .59 | — |
| 128 / equal, transfer of the 64 joint fit | −30041.71 ± .44 | −30053.19 ± .36 | −30049.71 ± .36 |

* [Frozen pilot](data/pilot.json) gave an independent signed scalar gain of [2.045 ± .107](data/score_base64_pilot.json) at 64. Its fresh direct energies were [−30060.62 ± .58](data/transfer64.json), [−30039.16 ± .48](data/transfer10.json) and [−30038.90 ± .40](data/transfer11.json) in cell order 64/10, 128/10, 128/11. The last job has 2.36 SE kinetic and 2.34 SE time differences. The larger refits used new training data. The first [64 density refit](data/refit64.json) had kinetic residual −19.32 ± 7.21. The [repeat](data/confirm64.json) gave +5.75 ± 7.64. The table pools both jobs, giving −6.79 ± 5.26 for this residual.
* Against the jointly optimized amplitude-only step at 64, the [joint singlet step](data/bridge_stackSamp_stackS.json) saved 1.008 ± .096 and [joint polarized step](data/bridge_stackPamp_stackP.json) .997 ± .138. Against the separate density fits those gains were [.171 ± .207](data/bridge_confirm64_stackS.json) and [.878 ± .249](data/bridge_refitP64_stackP.json). Step sizes differ between these fits. The contrast includes amplitude readjustment. The [joint singlet direct run](data/stackS.json) had a 2.07 SE time split.
* At 128 the joint step transferred from 64 beat the per-twist density refits for the stripe by [1.440 ± .369](data/bridge_refit10_stackS10.json) and [1.059 ± .328](data/bridge_refit11_stackS11.json). For the polarized state the transfer **cost** [2.275 ± .250](data/bridge_refitP10_stackP10.json) and [1.672 ± .300](data/bridge_refitP11_stackP11.json). On the 128/10 [same-spin exchange path](data/test_stackS10.json), minimum pair distance .4985, the old amplitude was bounded by 1.1e−8 times its local flank maximum. The new amplitude was .412 times its corresponding flank maximum. The complete spin-raising residual was 8.3e−14 or smaller.
* Simply averaging the two per-twist density solutions saved [1.036 ± .090](data/score_refit10_meanS.json) and [.854 ± .089](data/score_refit11_meanS.json) for the stripe, [.388 ± .038](data/score_refitP10_meanP.json) and [.383 ± .038](data/score_refitP11_meanP.json) for the polarized state. These paired estimates used test samples independent of the coefficient fits. The halves of the original 128 fits have substantially lower metric agreement than those at 64. Sharing information across twists addresses a measurable part of that noise.

## Further CPU stages

After the early fits, run the following from the research root. The stages depend on the preceding parameters or banks. `third` includes the extended kinetic check. Inputs and raw outputs are scoped to the research tree.

```bash
for stage in twins long2 sound replicate nextfit third walls liquids solids fluids; do
  bash day/replay.sh "$stage" || break
done
```

The two-twist steps train separate updates then average the resulting parameters. Both scalar coefficients and backflow change. The [initial 128 fit](twins.sh) uses every other configuration of the density refit runs, 12,288 per spin and twist. The [next step](nextfit.sh) uses 11,264 per spin and twist. Each test has distinct chains and seeds. The paired loss from removing a block is estimated by the [reverse scalar identity](remove.py) on separate samples. The configuration-wise kinetic metric and the alternative suppressed-pole diagnostic are saved separately. The former alone determines the trial steps. Selection and fit uncertainty are outside these Monte Carlo errors.

## Second-fit kinetic warning and confirmation protocol

[The second fit](data/twinSummary.json) had a significant discrepancy on the **polarized** 128/11 trial. On the **original projected stripe** the two-sampler audit above had already removed the earlier apparent imbalance. Do not conflate these tests. Combining the later polarized HMC, smaller-step HMC, MALA and longer-trajectory HMC gave a signed residual +6.32 ± 2.84 and a regularized pinned residual +3.76 ± .99. Across 221,184 draws the latter is a 3.78 SE discrepancy. [Partial balances](data/flux11.json) point to the short-range scalar pair field at +7.03 ± 1.57. [Twist 10](data/flux10.json) gave −.21 ± 3.55 for that field. This is a diagnostic on a selected problem case. There is no established cause and no post hoc correction to the estimates.

[Third step](third.sh) fitted new parameters using the original first runs of the second step. The [separate repeat](confirm.sh) kept those parameters fixed. It also regenerated the old polarized crystal at both twists with independent chains. The [paired comparison](contest.py) propagates the covariance of the signed energy difference and normalized spin cost on the shared second stratum, retaining equal twist weights. The normalized spin cost can be subtracted from a same-parent-twist energy saving only in the equal-twist average. At an individual twist the spin source changes.

```bash
for stage in confirm flux wide reproject crossing; do
  bash day/replay.sh "$stage" || break
done
```

Run the phase stage only after reproject and the density sweep. The kinetic report includes additional diagnostics on the second fit. Wider auxiliary proposals reuse the same configurations. No failed sampler is used to train a model. In the first polarized 64 fluid [pilot](data/gasP64.json) chain 2 did not move, despite 81% aggregate acceptance. The entire pilot is invalid. The replacement uses new seeds and accepts initial coordinates only with maximum absolute score below 13, then starts the full warmup. It screens no energies.
