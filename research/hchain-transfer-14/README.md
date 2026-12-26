# A prospective test at 1.4 bohr

**Research only.** At 200 spin multiplets both open STO-6G chains have lower stored-state DMRG energies than their historical 121-multiplet controls. The discarded-weight rule predicted the size of the gain to within 0.108 µHa per atom in all four comparisons. It overshot all four. It also overshot the [three preceding predictions at one bohr](../hchain-102-multiplets/README.md). Increasing the budget helped but the rule is optimistic at larger D.

## Test as specified before training

The [frozen predictions](https://github.com/jjoshua2/open-problems/blob/fa1871598eeca5a7efbebbf009e066b2d86e2091/research/hchain-transfer-14/FORECAST.md) use the archived D60 and D120 energy difference and maximum discarded weights of each target cell. Only the **rule** transfers. The exponent depends on the cell. The inputs are [rows 392 and 396](../hchain-102-multiplets/precursors.csv). The observed gains compare the tight contraction of the stored two-site MPS against the fixed historical D121 solver estimate. Positive means lower energy. Errors are observed minus predicted, in µHa per atom.

| N | Multiplets | Predicted | Observed | Error | Observed / predicted | Gain vs new D121 |
|---|---:|---:|---:|---:|---:|---:|
| 70 | 160 | 0.490592 | 0.488871 | −0.001722 | 0.996 | 0.507331 |
| 70 | 200 | 0.639323 | 0.601681 | −0.037642 | 0.941 | 0.620141 |
| 102 | 160 | 1.073672 | 1.051579 | −0.022093 | 0.979 | 1.075400 |
| 102 | 200 | 1.443509 | 1.336096 | −0.107413 | 0.926 | 1.359917 |

[All comparison values](tests.csv) · [Full energies and gains versus the 90-multiplet entries](energies.csv) · [Analysis](report.py)

The mean absolute error was **0.0422** µHa/atom. A fixed cubic law gave 0.3554, a quartic 0.2214 and zero gain 0.8696. The discarded-weight model beats those baselines here and passes both predeclared criteria. The four points share one spacing, two sizes and nested optimization paths. These are correlated checks of solver gains, without independent statistical error bars or an estimate of the remaining ground-state error.

## Where the forecast misses

The [additional test](https://github.com/jjoshua2/open-problems/blob/7fd27de71b62c0f168db531d06b8de0357508180/research/hchain-transfer-14/UPDATE.md) used the latest D121 to D160 gain to reset the scale while keeping p fixed. It was specified after H70 D160 and before either D200 result. The [increment data](increment.csv) show that the correction slightly worsened the mean absolute error for D160 to D200 at 1.4 bohr, from 0.0606 to 0.0635 µHa/atom. These two new controls were already close to the historical baseline.

The realized D160 to D200 gains are about 71% to 77% of the original increments across all three chains. The discrepancy is concentrated in the later step. As an exploratory check, [calibrate.py](calibrate.py) multiplies each prediction by the mean observed ratio on the other two chains. See [predictions](calibration.csv). The three retrospective absolute errors are 0.0029, 0.0131 and 0.0773 µHa per atom. This adjustment was chosen after seeing the data. The three cases share lengths or spacings. Reserve a different spacing for a future validation before using the ratio for planning. It does not estimate gains for an arbitrary interval.

## Training and controls

H70 started from random tensors at seed 1947. H102 used P200 at **one bohr**, retaining the site tensors while changing to the target Hamiltonian in its own symmetric Löwdin basis. This transfers orbital indices and quantum numbers. It does not transform the basis functions into one another. Three D80 sweeps preceded the D121 control on H102. Matching the historical estimate within 0.024 µHa per atom demonstrates a practical warm start on this cell. There was no matched cold H102 timing control.

The [H70 log](70/train.log) and [H102 log](102/train.log) retain all convergence warnings. H70 D121 missed the old estimate by 0.0185 µHa per atom. H102 reached the sweep limit at D80, D121 and D160 before satisfying the corresponding energy tolerance. Both D200 runs met the training tolerance. The one-site, fixed-D200 sweep with the tight operator is reported separately and excluded from the forecasts.

## Final stored states

| N | Total Ha | Ha per atom | Gain vs old D121 | Gain vs compressed D90 | Extra from one-site sweep |
|---|---:|---:|---:|---:|---:|
| [70](70/FINAL.tar.xz) | −35.792357893233 | −0.511319398475 | 0.603403 | 2.103303 | 0.001722 |
| [102](102/FINAL.tar.xz) | −52.110646627660 | −0.510888692428 | 1.341261 | 4.170271 | 0.005166 |

Gains are in µHa per atom. The saved states are block2 spin singlets. See the [70-atom](70/) and [102-atom](102/) logs and SHA-256 digests. Both archives reloaded in fresh processes with energy changes below 10⁻¹² Ha total. Separate spin expansions give |⟨S²⟩| below 2 × 10⁻¹⁵. Each passed 1,024 direct conditional draws with a maximum relative probability discrepancy below 9 × 10⁻¹⁴ against reverse contractions. The tiny single-site gains here suggest prioritizing more multiplets over further fixed-budget sweeps. That is a comparison of these schedules, without a fixed-time control. Neither trial was measured by the sampled scorer or changes an existing entry.

## Reproduction

Use Python 3.12 and the [previous setup](../hchain-102-multiplets/README.md) with PySCF 2.15.0 for these two cells. Use the chemistry module at [the pinned index](https://github.com/jjoshua2/open-problems/tree/e2a4c4a186b57dc1ef397217f89f11a868ef2458/verifier) and block2 0.5.4. Both [instance files](https://github.com/quantum-many-body-leaderboard/quantum-many-body-leaderboard/tree/8f93cdc52874c5da118c520485f6ce9b5d2eda16/data/Hchain) retain the six defining fields and omit the leaderboard rows. Start in this directory with a fresh cache for each cell. A working tree at a different revision can use the same commands with the pinned verifier directory first in PYTHONPATH.

```sh
H=$(realpath ../hchain-102-multiplets)
export PYTHONPATH="$H:$(realpath ../../verifier)"
export OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export NT=2 OMP_NUM_THREADS=2
python report.py
for n in 70 102
do
  (
    cd "$n"
    sha256sum -c SHA256SUMS
    mkdir -p run/restore run/tmp
    tar -xJf FINAL.tar.xz -C run/restore
    python ../verify_draws.py
    python ../integrals.py
    python ../run_cell.py prepare
    MPSDIR=run/restore python ../run_cell.py score FINAL
  )
done
```

[The integral builder](integrals.py) expands fourfold PySCF data one first-index slab at a time, preserving the order of the eight summands in the pinned symmetric Löwdin implementation. H70 used the verifier's full `chem.integrals` output during training. Running `python ../integrals.py check` on that cache reproduced the nuclear, one-electron and 24,010,000 two-electron entries exactly here. H102 used the slab method directly, with 108,243,216 two-electron entries. The check on H70 is cross-validation of the method, without a second full H102 build at this spacing.

For retraining, retain the integral and tight-operator caches and start with empty `run/tmp` directories. Use a working copy so the checkpoint writer cannot replace the published archive.

```sh
(cd "$H" && sha256sum -c SHA256SUMS)
tar -xJf "$H/P200.tar.xz" -C 102/run/tmp
for n in 70 102
do
  (
    cd "$n"
    OMP_NUM_THREADS=4 NT=4 python ../run_cell.py train
    python ../run_cell.py score D121 D160 D200
    OMP_NUM_THREADS=4 NT=4 python ../run_cell.py polish
    python ../checkpoint.py
  )
done
```

The recorded runs copied the newly saved files into a separate scratch directory for scoring during training. The sequential commands give the same evaluation procedure. Each stored-state contraction divides by the measured squared norm. The training MPO uses integral and operator cutoffs of 1e−11 and 1e−9. The tight MPO uses 1e−13 and 1e−17 respectively. Both use FastBlockedDisjointSVD. The operator approximation and finite sweeps limit the accuracy. Small changes in thread scheduling can alter the training path. The compact archives contain the FINAL state only, with the same internal tag in both directories. Never extract both archives into the same directory.
