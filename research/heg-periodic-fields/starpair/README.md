# Star14 versus the frozen #52 state at Γ

**Our two local bridge runs estimate a saving of 3.81 ± 0.21 µHa/e** for [Star14](../shells/star14_30.npz) over [#52’s checkpoint](../modes/cycle-14_30.npz). The cell is [HEG3D/sc_14_P_7_7_30](data/sc_14_P_7_7_30.json), seven electrons per spin at $r_s=30$. This is research sampling on two frozen trial states. See the independent verifier measurement below for an absolute energy.

## Which baseline?

The [December 26 audit](https://github.com/jjoshua2/open-problems/blob/research-index/audit/followup/updates.csv) identifies [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) by checkpoint SHA-256 `daa3b64b55fabe7b3d273a40d4a9e79713ee5de3986d060b5516889e69d88fb5`. The revised −22976.27 ± 1.28 estimate came from [Q-04’s two accelerated C++ runs](https://github.com/jjoshua2/open-problems/blob/research-index/audit/followup/accelerated.csv), **both using the first sampler**, 65,536 samples each. The [audit queue](https://github.com/jjoshua2/open-problems/blob/research-index/audit/followup/queue.csv) records `research_pair_passed=False`. We reevaluated the checkpoint on the same draws as Star14. Neither that historical number nor the older −22986.50 ± 8.47 estimate enters the subtraction.

## Fixed-configuration checks

The [independent NumPy calculation](reference14.md) uses both signs of each reciprocal vector, a complex orbital product and sums over distinct neighbors after grouping 27 images by particle. Its [60-row table](data/reference14.npz) uses flattened Cartesian bohr coordinates, spin up first. Against [state14.py](state14.py), the [maximum log-magnitude error](data/reference14.json) was $5.33\times10^{-14}$ with zero wrapped phase error, 28 negative amplitudes and no sign adjustment. Same-spin swaps, spin-block interchange, wraps, shifts and cubic symmetry passed. All 32 compression probes had negative log weight ratios including the Jacobian. Four uniform base cells cannot test the statistical compression gate on equilibrium samples.

The [native bridge](paired14.md) also checked both original NumPy evaluators. On three regular configurations chosen away from poles, log errors were below $1.7\times10^{-13}$, alternative Ewald splitting agreed within $1.7\times10^{-10}$ µHa/e and the two anchor kinetic traces agreed with finite differences within .0067 µHa/e. Directional gradient errors on one probe were below $8\times10^{-10}$.

## Independent production runs

Because the nodes move, the sampler covers both squared amplitudes. The [estimator](paired14.md) uses integration by parts only for the smooth factor on Star14’s own determinant. The controlled gain subtracts a signed, zero-mean flux term with coefficient one. Each chain deletion recomputes all ratios together. Values are µHa/e with one chain jackknife SE. The mean gives each independent run half weight and combines its SEs in quadrature.

| Run | #52 | Star14 | Raw gain | Flux | Controlled gain |
|---|---:|---:|---:|---:|---:|
| [A](data/pairA.json) | −22978.59 ± .91 | −22982.29 ± .99 | 3.71 ± .47 | .07 ± .59 | 3.63 ± .31 |
| [B](data/pairB.json) | −22978.76 ± .93 | −22982.84 ± .85 | 4.07 ± .46 | .09 ± .38 | 3.98 ± .27 |
| Mean | −22978.67 ± .65 | −22982.57 ± .65 | 3.89 ± .33 | .08 ± .35 | 3.81 ± .21 |

The controlled precision applies only to the difference. Both runs retained all 32 × 8192 draws after 1536 warm-up steps, saving every fourth transition. Half the chains started uniformly and half inside a cube of side $0.14L$. Normalized overlaps were .99747 and .99764 despite three and two sign disagreements. Energy weight ESS fractions exceeded .994 before autocorrelation. Controlled gain autocorrelation factors were 3.30 and 2.34, with largest block SEs .313 and .260 through blocks of 2048. All reported rank and folded split $\hat R$ values were below 1.0002.

**Warnings.** The excluded [short pilot](data/pairPilot.json) gave raw −.78 ± 3.49 and controlled +4.52 ± 1.56. In A the raw first-minus-second-half gain was +2.18 ± .92. Controlled time differences were −.23 ± .65 and +.01 ± .56, and uniform-minus-compressed differences were −.49 ± .62 and −.32 ± .54. B’s absolute Star14 start difference was +3.16 ± 1.62. Star14 kinetic residuals were −51.8 ± 57.2 and +.3 ± 19.1. Weighted residual magnitudes reached $2.62\times10^5$ µHa/e, and the residual autocorrelation factor reached 44 in A. Those tails leave kinetic balance weakly constrained even when the paired gain is precise. Both runs share the same sampler design and native implementation.

## Repeat

From `research/heg-periodic-fields/` with NumPy, SciPy and a C++ compiler with OpenMP, use fresh output stems. The [recorded commands](paired14.md) include the pilot. The two production runs took 441 and 475 seconds on four CPU threads, with process peaks below 378,000 KiB each.

~~~bash
export CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 OMP_THREAD_LIMIT=4 OMP_WAIT_POLICY=PASSIVE
nice -n 18 python3 starpair/reference14.py --configs work/starpair/repeat14.npz \
  --report work/starpair/repeat14.json --compare starpair/state14.py
nice -n 18 python3 starpair/paired14.py repeatA --seed 62401018 --step .215
nice -n 18 python3 starpair/paired14.py repeatB --seed 62401019 --step .18
~~~

## Independent verifier runs

**−22977.92 ± 2.96 µHa/e** on the unchanged upstream scorer, using the [alternate sampler](data/scorer/second.txt). The score is qualified with a warning on this reduced budget. It is a single local measurement. There is no successful full verifier pair here. The independent result is 4.64 ± 3.03 above the mean direct Star14 estimate. Neither determines the small gap to #52 by itself.

| Attempt | Budget and outcome | Wall time | Peak KiB |
|---|---|---:|---:|
| [Research-stable 2.2](data/scorer/summary.json) | Stopped manually during first job after 8,192/65,536 reported in 3,967 s. No energy. [Trace](data/scorer/research.txt) | 1h13m | 1,831,776 |
| [Upstream first](data/scorer/reduced.txt) | 8,192/8,192. −22978.48 ± 4.91. Failed split R-hat 1.0849. ESS and mode warnings. | 1h07m | 2,540,804 |
| [Upstream second](data/scorer/second.txt) | 49,152/49,152. Log-amplitude R-hat 1.0158 warning, energy R-hat 1.0028. | 3h10m | 2,737,772 |

The [original plan](plan.md) exceeded the likely four-hour budget for even one full first run at the observed rate. We changed to [reduced verification](reduced.md) with the original two upstream seeds. The longer run completed within its cap. No additional reruns. The second result uses 128 chains, 28,000 adaptive warm-up moves per chain, then 384 draws per chain with 14 single-electron proposals between draws. The verifier used finite differences of the signed wavefunction and its own Ewald calculation in bohr. It reports the largest of three uncertainties, here blocking. Bulk ESS 23,587, tail ESS 34,734, IAT 2.057, half contrast 0.63 SE, no stuck chains. All nine physics checks passed in both runs. In the second run the kinetic estimators differed by 1.04 SE. A 256-sample independent Hessian check had maximum relative discrepancy $6.84\times10^{-7}$. The 0.1% Hill statistic was undefined in both cards. The square-root tail test passed with exponents 5.75 and 4.29. The scorer requests independent verification because an extrapolated reference lies above this energy. Only QMBL can report an official result.

The [instance](data/sc_14_P_7_7_30.json) lists the [patunz variational entry](https://github.com/quantum-many-body-leaderboard/open-problems/pull/7) at −22883.44 ± .68. Our local score is 94.48 ± 3.04 below that value. [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52) had merged by the final live check on Dec 27, but only #7 had a published results file at upstream main `95a3d91b2`. Do not infer an official margin over #52 from the old feed.

### Reproduce the measurements

Use the separate index checkout at [83200af54](https://github.com/jjoshua2/open-problems/tree/83200af541c2609e1c07e0a810eca924ec948b7e), with Python 3.13 and the research requirements in its own environment. Set `INDEX` to its path, `RESEARCH_PYTHON` to that interpreter and `HEG_CORES` to four available physical CPU indices. The [plan with hashes](data/scorer/plan.json) records research scorer `93bfcc4760c29f6d48468a032815febfd22f6ccd`. The upstream scorer is [83528b6f](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be). Keep the venvs separate. Both [research](data/scorer/researchCheck.json) and [unchanged upstream](data/scorer/upstreamCheck.json) logpsi checks passed to $8.35\times10^{-14}$ on all 60 rows. See the [timings](data/scorer/timing.txt) and [script](replay.sh). The raw score text retains NaN and omits the host name. Set a fresh `REPLAY_DIR` for later runs.

~~~bash
bash starpair/replay.sh setup    # once, with uv and network access
bash starpair/replay.sh first
bash starpair/replay.sh second
# Optional full research protocol, high timeout risk on four CPU cores
bash starpair/replay.sh research
~~~

For the next check run full pairs on faster hardware. Preserve both seed-specific cards, assess the log-amplitude mode and tail diagnostics and evaluate the small gap by independent signed paired sampling. The bridge and the verifier answer different questions.
