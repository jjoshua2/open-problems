# Reproduce the energy comparisons

[Results](README.md) · [BCC plan](../../claims/X-bcc64-direct100.md)
· [FCC screen](../../claims/X-fcc136-swap-energy.md)
· [FCC confirmation](../../claims/X-fcc136-swap-confirm.md)

The launch pin was research-stable `986670bb285847f33a3fe917b9f64bea7a374723`.
The upstream statistics, kinetic gate and independent Ewald calculation
use `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`. These are solver runs.
None generates a verifier scorecard. Keep assertions on.

## Recovery

The first 16-chain FCC run completed on a shared AMD EPYC 9V74, GCC 14.2.0
and Python 3.12.16. The full [statistical report](screen/report.json)
survived the host outage. The original observation archives and the
per-position native reference receipt were unavailable afterward.
[Its log](../../log/2026-12-30-X-fcc136-swap-energy-Codex.md) records the
observed maximum errors and pre-disconnect checks. Replays may differ
across machines. The included programs reconstruct the fixed schedule.
The archived figures for this screen come from the original calculation.

The two unfinished experiments stopped without a usable result on that
host. [Restarted each bank from its original seed](https://github.com/jjoshua2/open-problems/actions/runs/52853713408)
on public CPU runners with four threads per job after rechecking both
builds. The [driver](https://github.com/jjoshua2/open-problems/blob/24f569d0f53d31fa21169fc0d495a4771a677bde/.github/workflows/gas-energy.yml)
pins the sources. Every sampling and analysis host runs its own local
native test on previously checked positions. FCC also runs the fixed
136-electron compiler regression. The compiler, CPU, runner job, artifact
IDs and SHA-256 digests are in the manifests. Earlier partial draws are
excluded. Each fixed seed contributes once.

## Replay from measurements

The [FCC analysis](https://github.com/jjoshua2/open-problems/actions/runs/52861016510)
checked every coordinate digest and the three extreme positions. We
recomputed the statistics locally from the measurements with identical
results. For BCC we retrieved both full position archives, checked all
digests, repeated the two source fixtures on a new Xeon Platinum 8573C,
and checked the four selected extremes. No second sampling job or
queued duplicate analysis enters the estimates.

The [run artifacts](https://github.com/jjoshua2/open-problems/actions/runs/52853713408#artifacts)
include measurement files for 30 days and the larger position caches for
three days from completion. The index also preserves all numerical measurement chunks, receipts,
checksums and selected stress examples independently of those artifacts.
The input weights are already tracked at their original paths.
Chain statistics reproduce the raw point estimates and jackknife errors.
Full time-dependent diagnostics use the numbered chunks.
Exact CPU charges and peak RSS are unknown. Do not add the elapsed
times of parallel jobs to estimate wall time.

Set `INDEX` to this checkout and `scorer` to the upstream verifier root.
Use Python 3.12, NumPy 2.5.3, SciPy 1.18.1 and JAX CPU 0.8.3.

```sh
set -eu
W="$INDEX/audit/gas-energy"
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
export PYTHONPATH="$W:$INDEX/audit/gas-replica:$INDEX/audit/gas-warm:$INDEX/audit/gas-order:$INDEX/audit/gas-refit:$INDEX/audit/gas-transfer:$INDEX/audit/bcc64:$scorer"
python "$W/test_energy.py"
mkdir -p banks
cp -r "$W"/{bcc,fcc}/measurements-* banks/
export GAS_MEASUREMENTS_ONLY=1
for d in banks/measurements-*; do (cd "$d" && sha256sum --check SHA256SUMS); done
for cell in bcc fcc; do
  python "$W/energy_report.py" "$cell"
  python "$W/sufficient.py" "$cell"
  cmp report.json "$W/$cell/report.json"
  cmp chains.json "$W/$cell/chains.json"
done
python "$W/energy_tails.py"
cmp tails.json "$W/fcc/tails.json"
```

This replay omits only the full coordinate digests. To verify those too,
download the corresponding position archives to `banks` using
`gh run download 52853713408 --repo jjoshua2/open-problems --dir banks --pattern 'positions-*'`.
Unset `GAS_MEASUREMENTS_ONLY` and repeat the reporting steps.
Regenerate the figure with `python "$W/plot.py"` and Matplotlib 3.10.8.
The [five tests](test_energy.py) check signs, normalization, state order,
uncertainty arithmetic and the original partition.

## Sample again

Use the [build and checkpoint digests](../gas-replica/REPLAY.md#sample-again)
and [strict compiler flags](../gas-transfer/REPLAY.md#sources).
Clone the public verifier at the upstream pin under `$INDEX/scorer` in
a disposable checkout. Put the solver tree from the workflow in
`$INDEX/source/qmbl-gas-rounds` for BCC or `$INDEX/source/qmbl-gas-rounds-spin`
for FCC. Use separate clean directories for each cell. In a clean Python
environment from the root of the disposable checkout, set `CELL` to
`bcc` or `fcc`, and `GITHUB_WORKSPACE` to that absolute root.

```sh
unset GAS_MEASUREMENTS_ONLY
source audit/gas-energy/qualify.sh  # installs the dependencies and enters data-run
if [[ "$CELL" == bcc ]]; then
  seeds="1006441 1006442"
  script=direct.py
else
  seeds="1363081 1363082 1363083 1363084"
  script=fcc_energy.py
fi
for seed in $seeds; do
  python -u "$W/$script" "$seed"
  m="banks/measurements-$CELL-$seed"
  p="banks/positions-$CELL-$seed"
  mkdir -p "$m" "$p"
  cp native.json "$m/"
  if [[ "$CELL" == fcc ]]; then cp probe.json "$m/"; fi
  mv "$seed"-*.npz "$m/"
  mv "$seed"-*-positions.npy "$p/"
done
python "$W/energy_report.py" "$CELL"
python "$W/sufficient.py" "$CELL"
OMP_NUM_THREADS=1 python "$W/verify_extreme.py" "$CELL"
```

For the earlier FCC screen use seeds 1363071 and 1363072 and the
argument `screen` in the last three commands. Both FCC schedules use the
same [initialization and swap rules](../gas-replica/REPLAY.md).
On a fresh machine requalify the build before any scoring. The packaged
JAX test requires exact signs, log and gradient error below 1e−6,
and absolute errors below 1e−4 µHa/e on both kinetic forms, potential
and total energy. The selected examples stay in the estimates.

## File layout and inference

A numeric suffix gives the zero-based offset of a consecutive chunk.
Warm files are excluded. Hashes cover the contiguous position bytes.

**BCC.** Each 256-block chunk has 128 × 64 direct rows, 32 × 64
other-state rows, relative signs and 256 × 64 order and log pairs.
Columns are local energy, log magnitude, Laplacian kinetic and gradient
kinetic. Cross-scores align with direct indices `3::4`.
The direct comparison uses the larger of whole-chain and blocking SE
per density, then quadrature. Compare the older #457 quote separately.
Each cross-check reweights the alternate state with normalized squared
ratios. All gains are parent minus joint, including on the joint density.

**FCC.** Each 128-cycle chunk has 128 × 8 vectors of parent log,
parent sign, trial log, trial sign and separate short-range spin counts D.
For the screen, energies have shape 2 × 16 × 8 × 5 on cycles `7::8`.
For confirmation, shape 2 × 32 × 8 × 5 on cycles `3::4`. Insert the sign
after log in the BCC column order. Each bank starts four chains high
and four low in D. Reorder as high then low for start checks.
In `parts`, `seed1` and `seed2` mean the two independent replicates.
For confirmation each contains two eight-chain banks, 81–82 and 83–84.
The [external pilot](../gas-warm/fcc/fcc-plan.json) fixes the signed
ratio scale, event thresholds and control coefficients. The primary
contrast is unadjusted. Use the larger of the whole-chain jackknife
and blocking SE of the influence. Event rates compare the first eight
measurement times with all remaining times. No observations are trimmed.

**Chain arithmetic.** In `chains.json` each row gives the chain means
of reference energy, squared ratio and squared ratio times alternate
energy. Subtract the third-column mean divided by the second-column
mean from the first-column mean. Reverse the sign for the BCC joint
bank. Repeat after each chain deletion, including re-normalization.
The separate `direct` array uses all BCC direct scores.
