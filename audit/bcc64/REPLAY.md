# Reproducing the polarized BCC 64 retry

The [reservation](../../claims/X-bcc64-strict-retry.md) concerns
`HEG3D/bcc_64_P_64_0_80` only. The 32+32 version uses the same spatial state.
Keep both entries frozen.

## Sources and precision

Use the [merged three-dimensional fix](https://github.com/jjoshua2/open-problems/pull/64).
The tested source tree at `b51bd649` matches the merge at `b306f836`. A binary built
with the old flags can change log amplitudes *between* configurations. The earlier
[precision audit](../heg113/PRECISION.md) explains why reusing positions is unsafe.
For the independent FCC code, [#65](https://github.com/jjoshua2/open-problems/pull/65)
merged at `fd7178a1`. It does not provide a BCC sampler.

| Artifact | SHA-256 |
|---|---|
| [Parent weights](https://github.com/jjoshua2/open-problems/tree/b51bd649a1879e9f7c0f49eeda44c6b1ee6d6ce4/qmbl-gas-rounds/states/HEG3D/bcc_64_P_64_0_80) | `11ca6f79fadf8c1134bc3db2607e9a9b5d83d1ee0812227dab13413a5416a800` |
| state.py | `8d602d4816f8b2308fe59c22498ffa5387d4fdf74c936110ad66d91e07df4c3c` |
| train/engine.cpp | `57404927ac5b1069b03dfb137055e7acaf0c970402225fb654f106019b396d9f` |
| train/engine.py | `5787848dc46e50090de40c51a724da55f145c8cf91f956267a47faf88457f227` |
| Tested libgas3d-strict.so | `1b294ce234eda34cae2d396df05f35015cc9b5c16b8ba23040e35295fd2abc8f` |

Intel Xeon Platinum 8573C, shared CPU, GCC 14.2.0, Python 3.12.16,
NumPy 2.5.3 and JAX 0.8.3 with x64. The double build uses
`-O2 -march=native -fno-math-errno -fno-strict-aliasing -fopenmp -shared -fPIC -fno-gnu-unique -DDIM=3 -DREAL=double`.
Use a clean build. Even with identical source, the native binary and trajectories
can change on another compiler or CPU. Check the packaged state again.

## Rebuild the parent

Run from an empty work directory. Set `OP` to the fork with the source
commit fetched and `INDEX` to the separate research index. The research
pin at reservation was `0cc96966`. Only the upstream numerical routines at
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` were used for independent
checks. No verifier score or full pair is produced.

```sh
set -eu
A="$INDEX/audit/bcc64"
mkdir rounds
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
UP=$(python "$INDEX/verify.py" --upstream --path)
export PYTHONPATH="$PWD/rounds/train:$PWD/rounds:$A:$UP"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=7 OMP_WAIT_POLICY=passive
export JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
python rounds/train/test_crystal_precision.py "$INDEX/audit/heg113/params.npz"
OMP_NUM_THREADS=1 python "$A/check.py" parent -
python "$A/bank.py" fit 8064201 64 192
python "$A/report.py" fit
python "$A/gate.py"
```

[bank.py](bank.py) draws 32 independent jittered lattice starts and 32 uniform
starts in the conventional box. Uniform starts receive 1,400 adaptive plain
Metropolis proposals. All chains then receive 50 rounds of 10 adjusted drift
moves and 5 plain moves with shared step adaptation. Production fixes both
scales and records after 4 drift and 4 plain moves. No chain or energy is
cut. Each observation records energy in µHa/e, log amplitude, Laplacian
and gradient kinetic estimators in µHa/e, and mean squared amplitude
of the six density waves at the original coordinates. The warm-up columns
are phase, move count, updated width (plain) or variance (drift), acceptance
and these five means for ordered and uniform starts in that order.

[check.py](check.py) compares compiled plain, drift and energy log amplitudes,
signs, all drift components, local energies, both kinetic estimators and the
potential against JAX derivatives and the upstream Ewald calculation.
[report.py](report.py) retains every gate of the upstream statistical
diagnostic. Unavailable statistics such as the fit to the largest 0.1% of
the sample below 50,000 observations are null. A chain standard error uses
the sample standard deviation of chain means divided by the square root of
the number of chains. Shared scale adaptation and slow modes limit its use.
[gate.py](gate.py) repeats the stopping rules used before fitting. The
parent must finish, clear the kinetic check, have no failing diagnostic
and agree with the previous estimate and across starts within three
combined chain errors. Warnings stay visible.

## Compare the two changes separately

Keep even chain IDs for fitting and odd IDs for testing, stratified by start,
with IDs counted from zero. The two sets share warm-up step adaptation.
The energy and order checks on all chains diagnose the parent. The paired
tests use only odd chains.

1. [fit.py](fit.py) embeds the frozen parent into a space with an extra
   round and order-dependent moves at zero. It checks that each zero
   extension preserves the function, signs and local energy. The original
   order polynomial, ramp and orbital parameters stay fixed.
2. Fit one regularized step per arm on the same 6,144 rows. The control
   updates the 360 existing move coefficients. The order arm adds 360
   linear slopes against global order, centered separately in each of the
   three rounds. The fourth arm adds the pair function, neighbor products
   and moves of a new fourth round (165 coefficients). Neither extension
   also receives the control refit.
3. The force is minus the covariance of log derivatives and local energy.
   Only for fitting, winsorize at ten median absolute deviations. Estimate
   the curvature by changes in the log derivatives on one short Metropolis
   move. Add a penalty on changes for 256 configurations with a squeezed
   pair. Select ridge strength on four chain folds from the fit set by the
   mean held-out quadratic forecast. Limit the linearized log change to
   0.085 RMS and 0.6 maximum centered magnitude. Check each update against
   central differences of its own log amplitude.
4. Freeze the separate checkpoints. [replay.py](replay.py) evaluates
   all three on the same 6,144 held-out positions. [report.py](report.py)
   recomputes the normalization after dropping each whole chain for
   jackknife errors, including comparisons to the refit. The effective
   fraction here describes weight concentration. It cannot detect missing
   modes or autocorrelation. No trimming is applied to any reported energy.

The signed ratio r is the trial wavefunction divided by the parent,
normalized so that the average of r² on parent samples equals one. With
local energies B for the trial and A for the parent, the primary difference
is the average of r²B − A. The diagnostic subtracts the average of r(B − A).
For real states in the same domain the exact cross integral vanishes by
Hermiticity, since it is proportional to ⟨parent|H|trial⟩ − ⟨trial|H|parent⟩.
This can reduce noise when A and B are close. Keep signs even for
node crossings. Normalization is estimated from the chains. Both estimates
can have finite-sample bias. This diagnostic does not turn reweighting into
an independent measurement. [Tests](test_paired.py) use a four-site symmetric
Hamiltonian with a sign change, and duplicate every row within each chain
to check the uncertainty calculation. A separate three-site test draws exact counts from a signed trial and checks the reverse comparison.

```sh
python "$A/test_paired.py"
python "$A/fit.py"
python "$A/replay.py"
python "$A/report.py" fit
```

[variants.py](variants.py) uses the actual three parameter layouts, without
adding zero stages. It differentiates the JAX log amplitude twice in x64.
The wavefunctions are real. A separate sign check guards the real logarithm
away from nodes. The independent potential uses the upstream Ewald routine.
Probes use held-out ordered chain 1 at step 1, uniform chain 33 at step 192
and chain 3 at step 1 with the closest pair squeezed to at most 0.55 rs.
The first two are ordinary samples. The third is a stress test only.

```sh
OMP_NUM_THREADS=1 python "$A/variants.py"
python "$A/archive.py"
```

[series.npz](series.npz) contains the uncensored parent series in
`rows[step,chain,column]`, acceptance by step, seed, fixed drift variance,
warm-up and hashes of positions. Rebuild positions with the command above
to refit. The position arrays are excluded from the small archive.
The three test arrays contain energy, log amplitude, Laplacian kinetic
and gradient kinetic, plus the relative sign and the test position hash.
To recompute all summaries from the saved series without a compiler or
a new simulation, run in a separate empty directory.

```sh
cp "$A"/series.npz "$A"/test-*.npz .
PYTHONPATH="$UP" python "$A/report.py" series
PYTHONPATH="$UP" python "$A/sensitivity.py"
```

[sensitivity.py](sensitivity.py) compares the first and last 96 observations
per test chain. It linearizes the normalized estimators to examine mixing,
tails and errors by blocking. For the raw difference the influence of a row
is r²(B − mean(r²B)) − (A − mean(A)). For the cross term it is
r(B − A) − mean(r(B − A)) × (1 + r²)/2. The code checks that the saved
position hashes agree. The tests perturb a sample's probability to check
both derivatives. These are post-fit diagnostics. The primary comparison
still uses all 192 observations and the whole-chain jackknife.

## Independent reverse comparison

The [checkpoint reservation](https://github.com/jjoshua2/open-problems/commit/3a0934fbc36ab0617740916faf6b84c4efb02031)
freezes the fourth round before this stage. Use the actual [fourth.npz](fourth.npz)
in a clean directory. Verify the hash before starting. A new fit on another CPU
can produce different coefficients. This stage uses none of the first run's
positions, tuned scales or random streams. Warm-up and the production moves are
the same as before. The new chain seed is 8064202, with 32 ordered and 32 uniform
starts, each recording 256 positions. This time **the fourth round supplies
the samples** and the original weights are evaluated on them.

```sh
cp "$A/fourth.npz" .
OMP_NUM_THREADS=7 python "$A/confirm.py"
OMP_NUM_THREADS=6 python "$A/reverse.py"
python "$A/confirmation.py"
```

[reverse.py](reverse.py) can also run in a separate terminal with `--watch`
while [confirm.py](confirm.py) is running. It writes each 64-step interval
once, checking trial log amplitudes against recorded values. It stores
the position hash, relative sign, both energy series, both log amplitudes
and both kinetic estimators in each interval. The position arrays stay local.
Sampling and rescoring can overlap, so their individual wall times cannot
be added to estimate the elapsed time of this experiment.

[confirmation.py](confirmation.py) reads the four `reverse-*.npz` files in
order. It rejects missing intervals or a mismatched checkpoint. To audit the
numbers alone copy those four files to a new directory and run
`PYTHONPATH="$UP" python "$A/confirmation.py"`. The first two results in
each group are the raw and adjusted **gain** (original minus fourth round).
Positive is better here. In [paired.json](paired.json) the orientation was
trial minus parent. Results from the selected first screen do not enter
the fresh comparison. The predeclared decision uses the unadjusted result
and the two starts. The early and late halves and estimates of uncertainty
from the influence functions remain diagnostics.

### Stress test on actual fourth-round samples

The first 4,096 observations contained one large positive excursion.
We chose the maximum trial energy there and both ends of the log ratio
range on that same interval. The zero-based indices in time-major order
are 3752, 2039 and 1310. From the scratch directory with the full
`confirm.npz`, the first reverse archive and the fixed weights, run

```sh
OMP_NUM_THREADS=1 python "$A/variants.py" --extremes
```

[The check](extremes.json) differentiates both packaged functions. It
does not select a replacement sample. The diagnostic `sensitivity_only`
in the [final report](confirmation.json) shows how the raw and adjusted
gains change if that observation or its entire chain is omitted. It
also checks the most influential row across the full series. Each shift
is the leave-out estimate minus the full estimate. All decisions use
the complete sample.

The post-hoc bootstrap uses 100,000 resamples with seed 8064299.
Each draws 32 ordered and 32 uniform chains with replacement, retaining
all steps and computing the raw difference with a new normalization from
sums over the sampled chains. It assumes independence between chains after
warm-up and cannot account for missing modes. The 2.5th and 97.5th percentiles
are a sensitivity check. The original rule uses the whole-chain jackknife.

### Packaged amplitude check

The [128 stored positions](configs.npz) are all 64 chains at steps 58 and
255 (zero based). Rebuild with `python "$A/configs.py"` from the full
confirmation series or use the archived file. With the [upstream environment](../../VERIFICATION.md)
(NetKet 3.22.4), run from a clean directory. Set `STRICT` to the absolute path of the extracted rounds tree. Use its
`state.py` and the QMBL data tree at `83547da665a3f3886f66a3c6fee1a46d10ba5f38`.

```sh
cp "$STRICT/state.py" .
python "$INDEX/verify.py" --upstream logpsi-check \
  --instance-file "$QMBL/data/HEG3D/bcc_64_P_64_0_80.json" \
  --state jax:state.py:build --params "$A/fourth.npz" --configs "$A/configs.npz" \
  > logpsi-check.json
```

The [check](logpsi-check.json) covered phases and amplitudes only. It did
not measure the energy or produce a scorecard.

### Crowded starts

Use the same 128 positions and the recorded fourth-round log amplitudes
from the four reverse archives. In a separate copy of verifier PR 28 at
`c7e8c623e18421dd4e6cddecef6a31365cea3d98`, the cluster code is identical
to that in `8c572327`. Set `DRAFT` to the absolute path of the former.
This is a post-fit stress test. Run from a clean directory.

```sh
cp "$A"/configs.npz "$A"/fourth.npz "$A"/reverse-*.npz .
PYTHONPATH="$STRICT/train:$STRICT:$DRAFT" OMP_NUM_THREADS=7 python "$A/crowded.py"
```

[crowded.py](crowded.py) uses all 128 positions, including the extreme.
The same 64 chains supply two hosts each. This differs from the default
host selection and does not produce an independent score. The seed is
8064228, with 1,000 adaptive moves per chain. The draft extends a borderline
verdict only. Final checks compare the highest log amplitudes and the most
crowded endpoints to JAX. As with the [113-electron diagnostic](../heg113/CROWDING.md),
a clear result cannot exclude other modes or repair a tail warning.
