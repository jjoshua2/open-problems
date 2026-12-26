# Repeating X-heg-guide31

Start in an isolated checkout of `codex/heg-guide31`, under `research/heg-periodic-fields`. These are research-only data. Full replay regenerates output JSON, so keep a separate copy of the archive for comparisons. No GPU. Run the scripts one at a time. The shell wrapper sets BLAS to one thread, passive OpenMP waits, a four-thread limit and no visible GPU. An outer nice increment of 4 puts the Python drivers at nice 16 on an ordinary login shell.

### Standard Python, no native binaries

```bash
nice -n 16 python3 guide31/reduce.py 3 4 5
```

This recomputes the ratios, same-chain differences and pooled uncertainties from the signed sufficient statistics. It cannot check sampling or local energies. The output lists gains in fluid, crystal, fluid-minus-crystal order.

### From the archived trial parameters

Install NumPy and SciPy for Python 3, g++ with OpenMP and the OpenBLAS development libraries. Use float64 throughout. The code uses the original triangular supercell. There are no leaderboard files to generate.

```bash
nice -n 4 bash grid/replay.sh build
nice -n 4 bash grid/replay.sh initial
nice -n 4 bash guide31/replay.sh 3 4 5
source grid/env.sh
nice -n 16 python3 guide31/control.py
nice -n 16 python3 guide31/report31.py analyze 3 4 5
nice -n 16 python3 guide31/transfer.py models
nice -n 16 python3 guide31/transfer.py fresh 3 4 5
```

This portion needs no old Monte Carlo banks. The committed 128/31 D, Smooth and neighboring fits must still be present. The first two batches ran sequentially in 6,255 seconds, before postprocessing. The cost rule allowed another batch since 3,518 seconds remained to the reserve cutoff and 1.10 times the average cost was 3,440 seconds. Reserve around three hours of sampling on four comparable CPU cores, 4 GiB of RAM and 5 GiB of free scratch. Actual contention varies. Use clean work directories. Missing banks cause regeneration, while existing crystal banks may be verified and reused. Use the previous [handoff](../grid/handoff.md) for the original independent local-energy audit.

### Projected forces and earlier controls

The paired tests on historical U and V and training on T, W, X, Y with holdout Z require original D banks. With a fresh checkout and the above build, regenerate only the needed ones as follows. This costs several additional CPU hours. Original sampling and transfer checks can use the existing banks in a separate verified checkout.

```bash
source grid/env.sh
nice -n 16 python3 - <<'PY'
from campaign import config,generate
from confirm import settings,langevin
for p in "GC":
    for t in range(2):
        for stage in "TU":
            generate(config(p,128,31,t,stage))
        for stage in "VWXYZ":
            c=settings(p,128,31,t,stage)
            if stage=="V":
                langevin(c)
            generate(c)
PY
nice -n 16 python3 guide31/transfer.py past
nice -n 4 bash guide31/cross.sh 3 4 5
nice -n 16 python3 guide31/reduce.py 3 4 5
```

The fast kernel is compiled locally by cross.sh. It requires no new packages. The optional historical panel requires U and V at all targeted sizes and densities. After reproducing the original grid data, run `source grid/env.sh` then `nice -n 16 python3 guide31/panel.py 64 128`. The kernels, metadata, seeds, evidence quality and measurements of computation cost are in the research branch. The all-in-one commands group individually run stages.

### Direct tests on new streams

For Grok or Muse, test the best supported amplitudes against both parent trials with an independent seed range and the signed bounded shift as a second crystal estimator. Do this in a clean worktree after building. Change the job suffix and seed range for every rerun. At 128 the occupations, vector ordering, density cutoff, second gate, cell and boundary phases must agree. The following example uses the two Cross parameters and four disjoint direct HMC banks. This is a proposed experiment.

```bash
source grid/env.sh
HEG_REPLAY=1 nice -n 16 python3 - <<'PY'
from campaign import config,generate
from bounded import remeasure
from report import readout
from verify import save
for p in "GC":
    for t in range(2):
        c=config(p,128,31,t,"U")
        c.update(name=f"grid{p}128r31Probe1{t}",fit=f"guide31{p}Cross",seed=c["seed"]+4200000)
        key=generate(c)
        if p=="C":
            remeasure(key)
save("nextCross128r31",readout(128,31,["Probe"]))
PY
```

The direct summary uses conventional crystal shifts. Check the paired shift change in each shiftgridC128r31Probe JSON before reporting a preference. The earlier U schedule costs roughly half an hour per four jobs. This size of run can test for large discrepancies. Resolving a tenth of a µHa/e by independent absolute energies will require many more draws.

### Additional checks

After sampling the three batches and evaluating the trial changes, run

```bash
source grid/env.sh
nice -n 16 python3 guide31/report31.py pool 3 4
nice -n 16 python3 guide31/transfer.py pool 3 4
nice -n 16 python3 guide31/split.py
nice -n 16 python3 guide31/digest.py
nice -n 16 python3 guide31/check_models.py
```

The last command needs only the built native code, archived models and small fixture file. It compares changes in log magnitude, sign, score, Laplacian and kinetic energy with a NumPy product rule using explicit complex exponentials. The parent model and Fourier term definitions are shared. This diagnoses implementation errors in the changes. It cannot assess mixing.

### Observed diagnostics and cost

The [digest](data/digest.json) records 9,190 seconds of measured sampling and projection runtime. The two force fits took an additional 113 s and 36 s. The maximum recorded peak among sampling jobs was 483,448 KiB. Allow extra memory for analysis and system libraries. These figures are per process. The sampling was done on four threads at nice 16, with BLAS on one thread and GPU access disabled.

| Quantity across fresh jobs | Fluid | Crystal |
|---|---:|---:|
| Integrated energy autocorrelation in saved draws | 2.26–2.39 | 1.28–1.43 |
| Effective energy samples per sampling second | 68–78 | 71–85 |
| Variance of ratio influence in (µHa/e)² | 2096–2154 | 2446–2563 |
| Weight fraction | .988–.989 | .633–.663 |
| Largest absolute weight divided by mean | 1.28–1.35 | 20–55 |
| Smallest charge motion rate | .716 | .843 |

Energy ESS uses a within-chain lag estimate. The separate weight fraction ignores time dependence. For every job four positions in every chain were checked with the frozen evaluator and hash, including potential, kinetic balance and full Fourier terms. Maximum discrepancy in these saved pinned quantities was below $4\times10^{-12}$ µHa/e. The original shifts and the bounded proposal on the same coordinates are correlated. Neither remeasurement nor changing the amplitude on a fixed bank adds independent draws.
