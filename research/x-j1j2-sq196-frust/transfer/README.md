# Stable signed Lanczos sampling and transfer

[Square verification package](entry/README.md) · [Selection plan](PLAN.md) · [All results](TABLES.md) · [Fresh transfer runs](confirmation.json) · [Square 196](square196.json)

**Follow-up.** [Full local verifier checks for pyrochlore 64 and shuriken 96](full/README.md) · [Six more first-order comparisons and four exploratory tests](extend/README.md) · [Square 196 CPU preflight](entry/README.md#square-196-cpu-preflight)

The original study below reports our own sampling results. No existing entry, verifier or submission was changed. The original square 196 attempt did not yield a scorecard.

## Two records against the research index

**64-site pyrochlore** on 2 × 2 × 4. A quadratic step on the archived first-order host gave −0.49790596 ± 0.00004919 per site versus −0.49652747 ± 0.00003680 on the indexed entry. This is a gain of 0.00137849 per site, 22.44 nominal combined SE. All start-group Hill fits exceeded 2.39. The 100% direct control at the same weights differed from the mixed mean by 1.69 combined chain SE.

**96-site shuriken** on 4 × 4. The signed step reached −0.44009187 ± 0.00002996 versus −0.43998185 ± 0.00001620, a gain of 0.00011002 or 3.23 nominal combined SE. Both pooled seed fits exceeded 2. The random group on seed 80341 had Hill 1.93/1.95 and the split halves differed by 2.30 SE. A separate full-ratio test at twice the draw count per chain yielded −0.44010231 ± 0.00002274. Its subgroup fits all exceeded 2.16. Keep the first warning. For this cell the evidence is more tentative.

Both comparisons use entries flagged for short warm-up. Quoted SE cover sampling noise only. The two fresh mixed seeds for each transfer use all 49,152 unmodified draws. The extra direct controls are post hoc and separate. No record credit for 96-site pyrochlore (poor tails) or square 100 at J₂ = 0.44 (missed the target). No claim that 5% or the tested coefficients are optimal. Fifteen other cells were screened in addition to square 196 at J₂ = 0.6. Pilot values did not enter any confirmation.

## What changed

For the frozen pair matrix f, host φ and Hamiltonian H, sample the signed state

    Φ = [1 − a t (H−m) + a² s ((H−m)²−w)] φ.

The previous study used a = 0.80. Use this step for the first pass. Fit the three-dimensional span on pilot draws only with project.py, then fix the step before new samples. The five percent kernel draws a fresh independent coin per opposite-spin proposal, preserving the symmetric exchange law. The rest use three-stage delayed acceptance. Both ratios satisfy detailed balance for the same |Φ|². Sample means include every draw and all starts. The sign still enters every local energy. A large negative local energy never causes trimming or a state-dependent choice of kernel.

For any fixed vector v the determinant of each up/down submatrix of f + d vvᵀ is affine in d. The same holds for each component of the fixed linear operator acting on φ. Thus the average of the signed amplitudes at ±d equals the original amplitude. The identity applies even when v is selected separately for each evaluated configuration, provided both displacements use that same vector and the polynomial coefficients stay fixed. It does not apply to the old nonlinear damping. Never average two local energies or two log-amplitudes.

* [Native](node.hpp) rebuilds near-singular endpoints canonically, chooses the largest inverse element, then displaces the associated two sites. It reconstructs the signed **linear and quadratic** moments relative to the original determinant before forming the full ratio. The squared host-exchange sum threshold is 10⁶. Determinants exactly zero in the native ratio representation are outside its supported domain. A nonfinite sample invalidates a run. No replacement draws.
* [JAX](entry/state.py) uses an independent SVD direction and opposite displacements. The trigger includes inverse entries over 10⁵ and nonfinite intermediate amplitudes. A 64-row internal loop bounds dense memory. It has the same polynomial and checkpoint as the frozen square-196 state. The general [adapter](transferred.py) also accepts the other fitted cells. Exact rank defects of two or more and severe cancellations at nodes of Φ still need special handling.
* [Regression](node-test.json) on the seed 22 trap and two worst mixed host-ratio configurations reduced the maximum local energy error from 3.28 × 10⁻⁶/site to 9.23 × 10⁻¹³/site against the earlier independent three-shift check. An intermediate version shifting only the quadratic contribution missed by 1.18 × 10⁻⁸. We replayed all early screens with both moments stabilized. The final screens use the corrected build.
* [Tiny exhaustive test](tiny.json) independently builds H and applies the polynomial to all 12,870 determinants of a 4 × 4 zero-magnetization example, including a forced singular value of 10⁻¹⁰. All signs matched. Exact and native mean energies differed by 2.1 × 10⁻¹⁵/site. The maximum pointwise local error was 9.72 × 10⁻⁸/site. Two 65,536-draw Monte Carlo checks came within 1.20 chain SE of the exact mean. This is a correctness test, not a variational result.

## What transferred

The two-step basis gives the clearest gain where the old state used only the first step. The second-order states on 96-site pyrochlore illustrate the risk of overfitting a step. The more aggressive step 1.02 looked promising in the training projection, then produced Hill fits below 2 on both fresh seeds. Square 100 at J₂ = 0.44 gave a pilot below the reference, then finished just above it in the two-seed comparison. No further step was chosen after inspecting confirmation draws. These tests support cell-by-cell calibration. They do not identify a universal best step or a new phase.

The 5% mixture used 36.3 CPU seconds per 24,576 draws on pyrochlore 64 versus 53.5 for the all-direct check. On shuriken 96 the two mixed runs took 143.5 CPU seconds for 49,152 draws in total versus 221.3 for the longer all-direct run of the same sample count. These are indicative costs with different seeds, chain lengths and concurrent load. The [earlier matched timing experiment](../acceptance/benchmark.json) is the controlled comparison.

## Reproduce

Start in this directory on the solver branch. Inputs and original output arrays are local to the repository. Python 3.13, NumPy 2.5.3, SciPy 1.18.1 and GCC 14.2 were used on a CPU. Set OPENBLAS_NUM_THREADS, MKL_NUM_THREADS and OMP_NUM_THREADS to one for analysis. Use OpenMP threads for native sampling. The original solver sources are in ../code. bootstrap.sh links them and compiles local shared libraries. The original preparation library had Git object a7bad6ccf70e4f922ad7d808d208cf4c68b06e43. Rebuilding locally can change individual trajectories.

* Point PYTHONPATH at [jjoshua2/verifier](https://github.com/jjoshua2/verifier/tree/ef72fc2531b5ccc99d86b4212b02b09378b9ffe7) for stats and sequential spin warnings. Run `bash repro.sh` for the stored-draw analysis and native regression. `bash tiny.sh` adds the exhaustive and sampling checks. Use a fresh directory for any run producing an existing sample path. Raw sample creation refuses overwrites.
* For the independent parity checks, use the pinned [QMBL verifier](https://github.com/quantum-many-body-leaderboard/verifier/tree/83528b6fd8fe40032b6ff8f5d33c30b8a3db42be) on PYTHONPATH and in its own Python environment. Run `bash parity.sh`. The first 256 evenly spaced log controls plus additional high-risk samples are compared to the dense JAX state, then NetKet constructs the full off-diagonal neighborhood for selected controls including energy extrema. The small files in [checks](checks) are amplitude references, weights and energy discrepancies. These controls test the Hamiltonian and local-energy implementation, not equilibrium.
* For fresh sampling use a separate copy with an empty out directory. Run `bash bootstrap.sh`, then `bash screens.sh`, `bash confirm.sh`, `bash direct.sh`, `bash validate.sh`. The drivers use the frozen checkpoints. To rebuild derived checkpoints instead, `python geometry.py` checks the supplied instances and converts the lattice archives, `bash other.sh` refits the 64-site coefficients and samples five lattices, and `bash train.sh` fits the new square-144 host and runs its pilot. The rebuild scripts also write their samples, so use separate copies. [PLAN.md](PLAN.md) records the selection criteria and seeds.
* NPZ arrays are chain-major. xs holds the spin configurations. The six columns in o contain the host energy, squared exchange sum, unshifted W diagnostic, signed polynomial factor, untrimmed total energy, and stabilized quadratic moment. The basis array stores the Hamiltonian action needed by project.py. The seven columns of a count direct and staged proposals, direct and staged accepts, first move, invalid status and stabilized endpoint evaluations. The info field includes checkpoint SHA-256, timing and arguments.

### Provenance

* Base code and square 196 inputs come from [b9a5512](https://github.com/jjoshua2/open-problems/tree/b9a55124c8cb70bab2ff854e853edef1a0736845/research/x-j1j2-sq196-frust). The original validation measurements are in [acceptance](../acceptance).
* Square 100 [refits](https://github.com/jjoshua2/open-problems/tree/1463ba3ce25d5a2794a92d1657adbf4f2599c8eb/research/x-j1j2-sq100-frust/runs) and square 144 [two-step states](https://github.com/jjoshua2/open-problems/tree/2cc32e72504c5995483fe61bd0de92b9b59b548e/research/x-j1j2-sq144-frust-044-046/runs) retain their archived host parameters. Square 144 at J₂ = 0.6 uses a newly fitted host with boundary signs (+1, −1).
* Pyrochlore 64 uses the pair matrix from [pyro64_refit.npz](https://github.com/jjoshua2/open-problems/blob/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/data/pyro64_refit.npz) with freshly fitted polynomial coefficients. The other four lattice states come from [the second-order archive](https://github.com/jjoshua2/open-problems/tree/60ea2a5484b5bca83538671f8f8b84acee0207a2/research/lattice-energy-factor/second/entry).
* [QMBL instances](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/37afc16722283f26a6d3697e79c9f3c3545e8f96/data) and [the comparison snapshot](baseline.csv) are retained with this study. The snapshot reproduces the research-index values before this study. PR fields denote existing entries only.

## Stable square-196 remeasurement

**−0.47703278 ± 0.00001233 per site** over 131,072 new unweighted draws, 0.00025278 below −0.476780. The same fixed state gave −0.47700640 ± 0.00002292 previously. Their difference is 1.01 combined SE. No new variational gain is inferred from that change. This is a two-seed native check with the full number of recorded draws per seed. It uses a different protocol from the independent verifier, including a shorter burn and no tempering.

| Seed | Energy/site ± maximum SE | Hill √n / 1% | Variance/site | Start z | Halves z |
|---|---:|---:|---:|---:|---:|
| 395041 | −0.47706204 ± 0.00001950 | 2.60 / 2.46 | 0.002576 | −0.15 | −0.54 |
| 681037 | −0.47700352 ± 0.00001671 | 2.32 / 2.34 | 0.002789 | −0.37 | +0.47 |

Combined Hill 2.51 / 2.41, lowest start fit 2.26. No immobile chain or severe stop. The second seed had three isolated consecutive repeats with a maximum run of two, all retained. Each chain accepted at least 9.67% of attempts. The two means differ by 2.42 combined chain SE, near the 2.5 cutoff. Half the observed gap is 0.00002926/site. That is a useful sensitivity check because only two seeds were used. It is separate from the quoted pooled chain, blocking and autocorrelation error. The largest draw supplied 4.25% of the sum of squared deviations on the second seed. See [both run diagnostics](square196.json).

The new 196-site runs used 6,644 CPU seconds total. On the validation draws the dense JAX adapter agreed with the native determinant checks on 534 controls, maximum signed log discrepancy 1.26 × 10⁻¹⁰. The independent NetKet Hamiltonian agreed to 3.05 × 10⁻¹²/site on 24 energy controls. Across all eight mixed transfer confirmation runs and the two all-direct checks, 2,668 amplitude and 119 energy controls agreed within 3.69 × 10⁻¹⁰ and 2.78 × 10⁻¹²/site respectively. No controls entered the sampling weights.
