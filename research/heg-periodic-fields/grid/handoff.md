# Repeating X-heg-cap-grid

Branch `codex/heg-cap-grid`, from Q-06. Use an isolated Linux checkout. The code writes its own measurement JSON, so a replay can overwrite local copies of the results. Start with a fresh work directory. No PR or entry files are involved. Use Python 3 with float64 NumPy and SciPy, CPU PyTorch for the independent audit, g++ with OpenMP and OpenBLAS headers/libraries. The launchers set four OpenMP threads, one BLAS thread, passive waits and no visible GPUs. An additional nice level of four outside the launcher brings Python to nice 16.

## Fastest useful checks

### Recompute the archived numbers from chain sums

From `research/heg-periodic-fields` run `nice -n 16 python3 grid/chaincheck.py` before modifying any output. The [portable audit](chaincheck.py) needs only standard Python and [signed chain sums](data/chains.json) plus the committed JSON. It verifies the model hashes and single-job statistics, pools numerators and denominators, and recomputes primary, confirmation and pooled values for both twists. It estimates the uncertainties of potential and slope directly on those linear combinations. Use `--export` only after regenerating banks and running `integrity`. This verifies the reduction of the data. The independent point evaluator and fresh sampling address separate questions. The compact sums alone cannot diagnose a slow mode within a chain.


### Build and test the independent evaluator

From the branch root, run

```bash
cd research/heg-periodic-fields
nice -n 4 bash grid/replay.sh build
nice -n 4 bash grid/replay.sh initial
nice -n 4 bash grid/replay.sh checkfixtures
```

The last command uses eight archived float64 configurations from the old cap and recovery banks. Expect about 1–2 minutes for that audit. [The method](oracle.md) also describes how to regenerate the original selection. The 64 audit uses two new banks. Run `bash grid/replay.sh start` then `bash grid/replay.sh audit64` under nice. On this machine the 64 pilots took about four minutes of sampling on six threads and the audit used one.

For another independent check of the original 128/30 cap, after building, run

```bash
source grid/env.sh
nice -n 4 bash grid/replay.sh frozen
nice -n 4 bash grid/replay.sh mala
nice -n 4 bash grid/replay.sh verify
HEG_REPLAY=1 nice -n 4 bash grid/replay.sh cap
```

These reproduce the registered streams. To get **new seeds** without overwriting the saved models, run the following after the two build stages, in a clean scratch checkout. This is the most useful independent test of the averaging result at 128/30. It samples both phases at the final boundary conditions and reports a direct signed comparison. Use the same four-thread environment.

```bash
source grid/env.sh
nice -n 16 python3 - <<'PY'
from campaign import config, generate
from initial import label
from report import readout
from verify import save
for p in 'GC':
    for t in range(2):
        c=config(p,128,30,t,'U')
        c.update(name=label(p,128,30,'Next')+'1'+str(t),
                 fit=label(p,128,30,'Smooth'), seed=c['seed']+2000000)
        generate(c)
save('next128r30',readout(128,30,['Next']))
PY
```

For a direct comparison of unchanged D states around the crossing, use r=31 instead of 30 in that loop and replace Smooth with D. Change the output key too. To probe the kinetic identity independently run

```bash
source grid/env.sh
nice -n 16 python3 - <<'PY'
from umbrella import run
for t in (0,1):
    run(128,31,t,rep=2,count=8192)
PY
```

A four-arm U comparison at 128 costs roughly 25–40 minutes on four CPU threads here, or about 8–13 minutes at 64. The two 8,192-draw guide jobs should take about 20–30 minutes. Allow at least 2 GiB RAM and 1 GiB scratch for individual tests. The host load varies substantially. These commands generate no leaderboard artifacts.

## Full replay

```bash
# Run from research/heg-periodic-fields, with no pre-existing work/day sample banks.
HEG_REFIT=1 nice -n 4 bash grid/retest.sh
```

This requests all three training solves. Omit HEG_REFIT to reuse the committed A through D states. The [stage list](retest.sh) also reruns the failed short Langevin ramp. Its nonzero exit is accepted only if the saved bank identifies a motion failure. The thread limit was reduced during the original job. The A stage began on six threads, the last solve was restricted to four CPUs and B onward used four threads. For standalone guide runs set `HEG_REPLAY=1` to bypass archived summary files. Some direct jobs reuse existing banks even with this flag, so keep the fresh-directory requirement. Roundoff can differ on other CPUs. The quality stage checks agreement with the rounded archive table and may flag genuine changes in independent reruns. Budget a day or longer on four threads, 25 GiB free scratch and 4 GiB RAM. The archived native banks occupied about 16 GiB, plus about 1.4 GiB for guide samples and shift remeasurements. No GPU was used.

* [campaign.py](campaign.py) maps every A, B, C training and T, U test job to its exact inputs. [confirm.py](confirm.py) adds V and WXYZ. V uses the Langevin function. The inherited sample2 flag records its original driver path, while the algorithm field and saved final flag specify the actual transition.
* [Analysis](report.py) includes both energy and kinetic coefficients. [digest.py](digest.py) joins the direct, charge-order and translation controls. [integrity.py](integrity.py) recomputes a subset of every original pinned bank, including the density mesh. [quality.py](quality.py) checks the rounded comparison table and the denominators of the signed density changes.
* Read [the new proposal](bounded.md) before copying the crystal sampling path. For fresh high-precision work, reproject all crystal jobs using `bounded.remeasure(key)` and compare the two signed results with a common chain deletion. Same-bank estimates are correlated. The maximum relative weight can be very different even for two valid estimators.
* Next try the joint shift proposal in production, especially at 64. Repeat the 128/31 guide with longer chains and independent shifts on its crystal partner. Freeze a smaller or regularized cubic subspace on one training split and compare on another. Check the size scaling on a third commensurate torus with additional inequivalent closed shells. Keep polarized results separate from an exact singlet or partial polarization study.

### Measured costs

The [resource report](data/quality.json) covers 248 valid direct banks with 10,924,032 saved configurations, including fitting data. They took 61,737 seconds of sequential wall time. The 24 solves at 64 and 24 at 128 took another 1,797 and 7,123 seconds. The largest recorded direct-process peak was 628,888 KiB. The independent oracle recorded about 0.75 GiB. These are process maxima, not a continuous measurement of all system memory. The CPU time budget for this round was at most about 101 core-hours. A clean replay can take longer because of other work sharing the host.

### Scope of replay

During this round the stages were launched individually. The all-in-one shell orders those same stages for convenience. The cached 64/128 fit and bank replay checks use [integrity](data/integrity.json) and the signed overlap checks use [quality](data/quality.json). All 96 T, U and V signed averaging comparisons retained positive leave-chain denominators. The smallest retained fraction exceeded .893. Signed weight efficiency reached as low as .030 in a crystal arm, so inspect tails before inferring small differences. [The check](bounded.md) changes the translation proposal and keeps the original draws. It does not remove the tails retroactively from the older averaging tests.
