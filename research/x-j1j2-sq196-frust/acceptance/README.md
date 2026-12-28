# Square 196 at J₂/J₁ = 0.6

Research sampling on the periodic 14 × 14 square in S·S units per site.
[PLAN.md](PLAN.md) fixed the mixed test before measurement.
[CROSSCHECK.md](CROSSCHECK.md) specified a further direct check after the two mixed runs.
All raw draws are in [out](out). No chain exclusions, clipping, capping or reweighting enter the reported means.

## Two different problems

The archived sampler first checks the squared host determinant ratio, then a guide ratio, then the correction to the final amplitude. At a host node the first two stages can reject almost everything even when the **product** would allow a move. The frozen seed 22 configuration has a host energy around −5866/site. That is the host, not the final state's local energy.

For a symmetric exchange let r be the signed host ratio, z the guide factor ratio and f the final factor ratio. With m(a) = min(1, a²), the staged kernel accepts with probability m(r)m(z)m(f/z). Direct accepts with m(rf). Both forward/backward ratios equal (rf)² when the ratios are well defined. An independent coin on each opposite-spin proposal chooses direct with probability 0.05 and staged otherwise. This fixed mixture preserves detailed balance. There is no switch triggered by a large energy. Both algorithms keep the sign in the local-energy sum.

Starting 32 replicas on the archived trap, all 32 moved within 5 proposals for direct and within 146 for the mixture, with medians 1.5 and 38.5. Count all attempted proposals. The staged seed 22 run stayed stuck for all 64 recorded draws on one chain. Even after fixing escape, the archived POLY=0.85 state failed at least one pooled Hill check on both pilot seeds for both direct and mixed. See [screen.json](screen.json). Simply changing the acceptance rule cannot fix the state's local-energy distribution.

## State and estimate

Keep the host φ from [two](../runs/two_0.6_bc11.npz) and its coefficients t, m, s, w. Use the signed state

    [1 − 0.80 t (H − m) + 0.64 s ((H − m)² − w)] φ.

The archived state has a nonlinear damping factor. This polynomial removes it. The default --poly argument is ignored when --scale is nonnegative. We screened both two and refit and projected H and the squared residual in the three-dimensional span on the training draws only. A penalty of 0.2 suggested multipliers 0.796 and 0.674 for two. We chose 0.80 and its square before opening the new seeds. A more aggressive energy-only optimum had much larger estimated variance. There is no claim that these coefficients or 5% are optimal.

Each run used half stored and half random starts, 200 host preparation sweeps plus one draw with the guide, 80 target burn sweeps and 384 draws every 2 sweeps per chain. The primary estimate across 128 chains and 49,152 draws is **−0.47700640 ± 0.00002292**. The independent-chain SE is 0.00001800. We quote the largest of blocking, IAT and chain estimates. The two seeds differ by 0.87 combined chain SE. The reference is −0.476780 with no stated uncertainty. The previous indexed estimate −0.476846(53) had a frozen-chain exclusion. The nominal improvement over that estimate is 0.0001604 (about 2.8 combined SE). The earlier −0.477201 estimate used a different evaluation and is lower. This is a new result under the stated direct-sampling checks, not an official leaderboard result.

| Mixed seed | Energy/site | Conservative SE | Variance/site | Hill √n / 1% | Stored vs random in SE | Split halves in SE |
|---|---:|---:|---:|---:|---:|---:|
| 57013 | −0.47699067 | 0.00003221 | 0.002759 | 2.36 / 2.32 | 0.64 | −0.25 |
| 81233 | −0.47702212 | 0.00003130 | 0.002818 | 2.44 / 2.39 | 0.25 | −0.60 |

Every start-group fit exceeds 2.15. Pooled fits across the two mixed runs are 2.28 and 2.36. No consecutive recorded configurations were identical within any mixed validation chain. No severe sequential stop fired. Fits below 3 still merit caution. Hill estimates are noisy, correlated and sensitive to the threshold. This finite test cannot establish finite variance, equilibrium, or a bound on unseen events. [Diagnostics](holdout.json) include extrema and per-group details.

## Equal work and timing

The panel uses the same state, 32 chains × 96 draws with the same preparation, burn and thinning, three seeds in balanced order on eight OpenMP threads. CPU seconds cover preparation and sampling, excluding file writes, JIT and diagnostics. Costs are mean CPU time × mean squared SE, the estimated cost-times-variance for the equal-weight panel mean. The alternative uses independent-chain SE alone.

| Direct probability | CPU seconds per run | Acceptance per attempt | Cost × 10⁶ | Chain cost × 10⁶ | Longest identical run |
|---|---:|---:|---:|---:|---:|
| 0 | 168.8 | 9.59% | 63.31 | 53.63 | 96 |
| 0.05 | 157.5 | 9.82% | 1.16 | 1.07 | 1 |
| 1 | 224.8 | 11.78% | 1.75 | 1.21 | 1 |

The mixture used 30% less CPU than direct at fixed work, and 11–33% less estimated CPU at fixed precision. Three seeds give a noisy efficiency comparison. Full seed 44 had Hill 1.80/1.71. All three mixed panel runs passed both pooled fits. On seeds 33 and 44 the mixture costs about 1–2% more per run than staged. Staged seed 22 is unusable even though both Hill fits look excellent. One chain accepted zero moves while all others continued. Always inspect individual movement.

The fused evaluator builds the next matrix directly and groups contractions by shared endpoint. An early pivot sign error failed a reference test and was corrected before fitting and measurement. Replaying mixed seed 33 with the unfused reference yielded identical spins for every draw, maximum energy difference 1.77 × 10⁻¹³/site, CPU 193.4 → 158.1 seconds. This 18% saving is a separate comparison. See [benchmark.json](benchmark.json) and [panel.json](panel.json).

## Independent checks and limits

A fresh 100% direct run on seed 94567 yielded **−0.47698495 ± 0.00003463**, 0.71 combined chain SE from the mixed mean. Hill fits were 2.24 and 2.30, both groups ≥2.16, variance/site 0.003408. Stored vs random differed by 1.89 SE. The largest draw accounted for 15.6% of that run's sum of squared deviations, versus 5.8% and 11.4% in the mixed runs. This influence is one reason to keep monitoring rare events. The direct result stays separate. See [validation.json](validation.json) and [direct.json](direct.json).

* Rebuilt the lattice independently and matched all 392 J₁ and 392 J₂ bonds. Checked the signed polynomial against a dense JAX contraction on all 73,728 validation configurations. Maximum absolute log-magnitude discrepancy 1.35 × 10⁻⁷ or less and zero phase discrepancy. All three isolated logpsi-check runs passed on 132 controls each. This is not a full verifier pair.
* For each seed, independently rebuilt the neighbors and evaluated nested Hamiltonian actions on six controls including energy extrema. The worst error was below 1.5 × 10⁻⁸/site. Recomputing 16 energies per seed with the verifier's NetKet Hamiltonian and dense JAX amplitudes gave a maximum discrepancy of 4.51 × 10⁻⁸/site. See [dense-holdout.json](dense-holdout.json).
* The same dense test **failed** the 10⁻⁶ tolerance on the frozen staged control ([dense.json](dense.json)). Its matrix condition number is 2.54 × 10¹⁰. A difference of 6.59 × 10⁻⁶/site there is a numerical issue separate from the mixing failure. We preserved it.
* [condition.py](condition.py) exploits the exact affinity of each determinant under a rank-one update. Since the polynomial in H is fixed, interpolate the signed amplitudes at opposite shifts, then form ratios. A common shift for the entire neighborhood can push another configuration near a node. Choosing the direction and scale per configuration instead gave agreement within 4 × 10⁻¹²/site across three shifts on the worst host-ratio draw of each mixed run and the staged trap. The trap energy is approximately −0.44602612448. The native trap value differs by 3.28 × 10⁻⁶/site and the two mixed controls differ by at most 1.48 × 10⁻⁸/site. See [condition.json](condition.json). This is an offline diagnostic. The production sampler and JAX adapter still use FP64 inverse formulas and have no guaranteed accuracy at arbitrary host nodes. No recorded value was replaced. Test a stable fallback for both endpoints before relying on this near singularities.

## Reproduce

Use the experiment directory directly above this one. The pinned solver inputs are from b9a55124c8cb70bab2ff854e853edef1a0736845. The Hamiltonian instance is [the QMBL file](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/blob/37afc16722283f26a6d3697e79c9f3c3545e8f96/data/J1J2/square_196_P_0.6.json). Set V to a checkout of [the research diagnostic runtime](https://github.com/jjoshua2/verifier/tree/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7). It supplied stats, sequential diagnostics, the Hamiltonian and isolated amplitude checks. No changes to the submission verifier. Tested on AMD EPYC 9V74 with GCC 14.2, Python 3.13, NumPy 2.5.3, SciPy 1.18.1, JAX 0.8.3 and NetKet 3.23.0. Timing and bitwise trajectories can vary by build.

For a replay of saved data, use a fresh directory for the out link. The code reads measured arrays without importing the native solver.

```sh
export PYTHONPATH="$V" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ln -s acceptance/out out
python acceptance/verify_results.py
python acceptance/benchmark.py
python acceptance/fit.py out/train-two-*.npz
python acceptance/report.py out/panel-*.npz out/reference-33.npz
```

For fresh sampling, use a separate checkout without the out link. The run driver refuses to overwrite existing draws. The inherited driver uses code/libpair.so for preparation. Rebuild it locally from the matching source when needed.

```sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=8
mkdir out
(cd acceptance && bash build.sh)
g++ -O3 -march=native -fno-math-errno -fopenmp -shared -fPIC -Icode acceptance/audit.cpp -o acceptance/audit.so
bash acceptance/bench.sh
```

Run the commands in PLAN.md and CROSSCHECK.md from the same directory. For the original pilots, compile pilot.cpp as pilot.so with the first command in build.sh adjusted for those filenames, and use pilot.py for first, match11, trap and exact22. The remaining runs use run.py. The info field in each NPZ contains all arguments, checkpoint hash and timings. The archive also includes the original staged failure, so the full history is available.

For the following checks use either set of draws, the audit library above, and a local copy of the linked instance named instance.json. Set CORES to available CPU IDs for taskset.

```sh
export V PYTHONPATH="$V" JAX_PLATFORMS=cpu
python acceptance/pack.py runs/two_0.6_bc11.npz state.npz
for seed in 57013 81233 94567
do
  python acceptance/audit.py out/*-"$seed".npz
  bash acceptance/check.sh "$seed"
done
python acceptance/dense_check.py out/hold-*.npz out/direct-94567.npz
python acceptance/condition.py out/panel-22-0.npz out/hold-*.npz
```
