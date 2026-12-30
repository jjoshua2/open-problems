# Reproduce the gas warm-up and variance checks

[Findings](README.md) · [Training inputs](../gas-order/REPLAY.md#rebuild-positions-and-checks) · [Toolchain](../gas-transfer/REPLAY.md#sources)

The [BCC](../../claims/X-bcc64-long100.md), [FCC](../../claims/X-fcc136-warm.md),
[matched launch](../../claims/X-fcc136-mixedburn.md) and [production](../../claims/X-fcc136-mixedcheck.md) reservations give the pre-claim index
revisions. Research pin `248067cfa4da20afa2d92c50c1670c1254aa2b9b`.
These are solver diagnostics. The upstream pin
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` supplies statistical checks and
independent Ewald energies. No scorecards. Python 3.12.16, NumPy 2.5.3,
SciPy 1.18.1, JAX 0.8.3 CPU x64, GCC 14.2.0, Xeon Platinum 8573C.
Timings overlap on a shared host. Exact core-hours and peak memory are unknown.

The [parent hashes](../gas-transfer/REPLAY.md#sources) refer to the
strict solver inputs. Joint BCC weights have SHA-256
`27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2`.
The robust FCC checkpoint from commit `1e77ae97` has SHA-256
`8a38b3321f2b19c568fc51a9767aea43f82e4325f49f9941dc22ad6d0766e243`.

## Compact replay

Use Bash in an empty directory with the checkout's absolute path in
`INDEX`. Keep Python assertions enabled. This part needs no solver binaries.
The BCC blocks are disjoint consecutive time segments of the same 32 chains.
[Restore](chunks.py) checks element hashes on concatenation. No additional
chains or replicates come from splitting the file.

```sh
set -eu
python "$INDEX/verify.py" --pins
W="$INDEX/audit/gas-warm"
D="$INDEX/audit/gas-order"
R="$INDEX/audit/gas-refit"
A="$INDEX/audit/gas-transfer"
B="$INDEX/audit/bcc64"
UP=$(python "$INDEX/verify.py" --upstream --path)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
COMMON="$W:$D:$R:$A:$B:$UP"
export PYTHONPATH="$COMMON"
mkdir bcc fcc
cp "$W"/bcc/*-plan.json bcc/
cp "$W"/fcc/{*-plan.json,history-*.npz,paired.npz,mixed.npz,production.npz} fcc/
(cd bcc && python "$W/chunks.py" restore "$W/bcc" && python "$W/report_long.py" && python "$W/stability.py" && python "$W/absolute.py" bcc)
(cd fcc && python "$W/report_warm.py" && python "$W/report_mixed.py" && python "$W/absolute.py" fcc)
(cd fcc && python "$W/starts.py" && python "$W/plot_warm.py" && python "$W/report_production.py")
python "$W/test_warm.py"
```

[Tests](test_warm.py) check signed cancellation on a finite symmetric Hamiltonian,
periodic kinetic identities, effects of shared starts, an exact matched test,
the archived launches, independent chain-sum estimates and deletions, and
the identities of the dominant samples. [Pilot cutoffs and slopes](frozen.py)
use the earlier [FCC](../gas-order/fcc/fresh.npz) and [BCC](../gas-order/bcc/pilot.npz)
observations. Those observations are never included in the new means.

## Full replay

Use a separate empty directory with the variables above and a clone of
the fork at `OP` containing both training commits. Use the earlier
[build instructions](../gas-transfer/REPLAY.md#sources). The native engine,
CPU features, math libraries and thread count can affect random paths.
A changed binary must be validated separately. The scripts check the hashes
of the actual binaries and candidates used here. Use separate Python processes
to avoid mixing the two engine modules.

```sh
ROOT="$PWD"
mkdir rounds spin br4 fr4
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
git -C "$OP" archive fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b:qmbl-gas-rounds-spin | tar -C spin -xf -
python "$W/frozen.py"
cd "$ROOT/br4"
export PYTHONPATH="$ROOT/rounds/train:$ROOT/rounds:$COMMON"
cp ../bcc-plan.json .
cp "$R"/bcc/{train100.json,check-joint.json,joint.npz,matched.npz,motion.npz} .
python "$W/absolute.py" bcc --fit
OMP_NUM_THREADS=5 python -u -c 'from trace100 import simulate; simulate(seed=1006421, half=16, blocks=2048)'
python "$W/report_long.py"
python "$W/stability.py"
python "$W/absolute.py" bcc
OMP_NUM_THREADS=4 python "$W/stress_warm.py" bcc --select

cd "$ROOT/fr4"
export PYTHONPATH="$ROOT/spin/train:$ROOT/spin:$COMMON"
cp ../fcc-plan.json .
cp "$D"/fcc/{models.json,numerics.json,ordinary.npz,robust.npz} .
python "$W/absolute.py" fcc --fit
OMP_NUM_THREADS=4 python "$A/probe136.py" >probe.json
OMP_NUM_THREADS=4 python -u "$W/branch136.py"
OMP_NUM_THREADS=3 python -u "$W/mixed.py"
OMP_NUM_THREADS=3 python -u "$W/production.py"
g++ -O2 -std=c++17 "$W/draws.cpp" -o draws
OMP_NUM_THREADS=1 python "$W/reject.py"
python "$W/report_warm.py"
python "$W/report_mixed.py"
python "$W/starts.py"
python "$W/plot_warm.py"
python "$W/report_production.py"
python "$W/absolute.py" fcc
OMP_NUM_THREADS=1 python "$W/stress_warm.py" fcc --select
OMP_NUM_THREADS=1 python "$W/stress_warm.py" mixed --select
OMP_NUM_THREADS=1 python "$W/stress_warm.py" production --select
```

For an independent check of only the archived extremes, copy the corresponding
`extreme*.npz` into the same solver directory and omit `--select`.
[Selection](stress_warm.py) checks the SHA-256 of the full position tensor before
extracting any rows. Indices flatten arm, observation and chain in C order.
The BCC risk metrics use only blocks with an energy. [Packaged checks](../gas-transfer/validate30.py)
require sign agreement, log and gradient errors below 1e−6 and kinetic,
gradient kinetic, potential and energy errors below 1e−4 µHa/e. No observation is discarded.

## Reuse the launch on this parent

For a new solver experiment on the **same 136-electron parent at rs 30**,
validate the binary as above, choose a fresh seed and keep the existing
production budget. The function below includes the first production
cycle. Do not discard that output or repeat the cycle. Keep both the
warm-up history and the first observation in the new archive.

```python
import numpy as np
from frozen import base
from mixed import initial, trace

# E is the checked strict engine, p the frozen #465 parent.
rng = np.random.default_rng(fresh_seed)
widths = np.r_[1.0, np.load(base / "fcc/fresh.npz")["warm"][:, 0]]
x, history = trace(E, p, initial(E, rng, chains), rng, widths=widths, mix=True)
tau = widths[-1]
first_log = history["logs"][-1]
```

For another wavefunction or density, pilot the widths and threshold
separately. This recipe does not modify the verifier or any active pair.

## What the arrays measure

* [BCC](../gas-order/trace100.py) follows the [earlier schedule](../gas-order/REPLAY.md#estimation-details).
  Uniform starts receive 1,400 plain warm-up moves. Both groups then receive
  500 drift and 250 plain moves. Each block has four drift and four plain proposals.
  The 65,536 order and log measurements include 16,384 positions scored under
  both states, spaced four blocks apart. The joint state supplies the density.
  [Analysis](report_long.py) keeps the groups, chains and time slices intact.
  [Sensitivity](stability.py) deletes each whole chain and re-estimates the
  chain error on the remaining 31, without altering the primary estimate.
  It varies the number of upper order statistics in the Hill fit from 32
  to 512. This is a sensitivity check, with 128 the original square-root
  choice. The ratio check uses all 16,384 measured positions.
* [FCC](branch136.py) uses 24 uniform starts, adapting the common drift width for
  20 blocks of ten proposals. At move 200, fork each chain. Give the second
  copy another 400 drift proposals with frozen width. Use disjoint spawned
  streams for both production paths and the extension. Each observation
  follows ten drift and ten plain moves at time steps tau and tau/8. The parent
  supplies the density. `rows` axes are state, arm, time, start and field
  (µHa/e, log magnitude, sign, Laplacian kinetic, gradient kinetic).
  [Rates](report_warm.py) count absolute paired influence above the old 95th
  percentile and parent energy distance above its own old 95th percentile.
  Compare the first eight draws to the last 24 by paired within-start differences.
  Each arm has 192 early and 576 late observations. Shared means average the
  two arm estimates, with both copies deleted together in each jackknife.
  The common width adaptation is a further source of dependence.
* [Mixed warm-up](mixed.py) first repeats three archived launches through
  observation one. It checks the entire adaptation schedule, last acceptance
  pair and all retained first log magnitudes. The independent 128-start test
  uses the same initial configurations in both arms and identical per-block
  widths frozen from seed 1363011. The mixed arm uses seven drift and three
  plain proposals per block. It has the same proposal count as the all-drift
  arm. Both then take ten drift and ten plain moves. `logs` includes the
  initial state, 20 warm-up endpoints and these last two endpoints.
  [Matched counts](report_mixed.py) use a two-sided exact binomial test on
  discordant pairs at move 200. The log cutoff −200 is state-specific.
  A difference in first energies does not estimate the equilibrium energy.

* [Independent mixed production](production.py) uses 32 new uniform starts with
  the same fixed schedule as the matched mixed arm. The first observation
  is the final pair of steps in `trace`. All 64 cycles supply logs and
  signs. Every second cycle supplies both energies. The [report](report_production.py)
  computes split R-hat on all signed ratios. Its first eight energy rows
  span 16 cycles. No direct early-rate comparison with the shorter-spacing
  arms is implied. A tail estimate below three flags unresolved risk here.
* [Shared-start analysis](starts.py) is exploratory. Correlate two vectors
  of event counts in the same start order, then omit the most represented
  start from both arms and recompute the influence and all counts at the
  same frozen cutoff. Binary-event R-hat is only descriptive. The continuous
  ratio check uses the signed amplitude ratio in each arm, including
  the externally fixed scale.

### Reconstructing rejections

[Random draws](draws.cpp) use the original libstdc++ generators and walker
offsets. [Proposal replay](reject.py) takes the four stationary historical
paths and reconstructs all 210 drift proposals from their initial positions,
checking that each log acceptance ratio falls below the log uniform.
For a move from x to y, the target log ratio is twice the change
in log magnitude. Add half the difference in squared standardized
forward and reverse noise, with the engine's per-electron drift cap
of 15 bohr. The following ten plain moves have symmetric proposals.
Recompute their accepted updates in sequence and check the retained
log magnitude against the archive. These paths were selected because
they stayed stuck. They cannot estimate the incidence of the problem.

## Variance controls

Write p for the real sampling wavefunction, q for the other wavefunction,
A and B for their local energies, and r = q/(c p) **with sign**. The
positive scale c is fixed by the earlier pilot. Under the normalized
p² density, the expectation of r(B − A) is proportional to
⟨p,Hq⟩ − ⟨Hp,q⟩, zero by self-adjointness. Let D be Laplacian kinetic
minus gradient kinetic. Integration by parts with periodic boundaries
gives mean zero for D of p and for r² times D of q. The FCC kinetic
contrast subtracts the former from the latter. A zero mean does not
guarantee finite variance near nodes.

[Paired analysis](controls.py) first computes the ordinary gain from
the mean of A and the r²-weighted mean of B. The sign is always parent
minus trial. With w = r²/mean(r²), its influence is the appropriately
signed difference between A − mean(A) and w times B centered on its
weighted mean. Fit each slope separately on the old pilot by regressing
this influence on the control. Subtract the frozen slope times the
**uncentered, unnormalized** control mean on fresh data. The fixed
scale stays unchanged even inside chain deletions. The energy weights
are recomputed on each deletion. The legacy `adjusted` field in the
earlier contrast routine is a separate self-normalized diagnostic.
Use `controls` for the present test.

[Direct analysis](absolute.py) is a secondary check on the absolute
mean of A. It fits on pilot chain means, using D of p and the signed
control separately. It needs no energy reweighting. All corrections
have zero population mean under equilibrium and the stated assumptions.
They cannot remove a bad launch, prove stationarity, or eliminate
finite-sample bias in a ratio. No score uses the adjusted numbers.

Variance ratios are squared ratios of chain jackknife errors. The
descriptive intervals resample paired leave-one-out values 5,000 times
(seed 1363041). They can miss events absent from the sample.
The efficiency estimate divides raw variance by adjusted variance and
multiplies by fresh time over fresh plus pilot time. It charges the prior
sampling and relevant paired scoring once, excluding fitting, checks,
analysis and setup. The direct comparison assumes the same paired data
are already being generated. Timing is unsuited to forecasting the
standalone cost of scoring a second state.
