# Reproduce the parent and ratio studies

[Findings](README.md) · Reservations for [BCC](../../claims/X-bcc64-parent100.md),
[FCC exchanges](../../claims/X-fcc136-exchange.md), [trajectories](../../claims/X-fcc136-hamiltonian.md)
and [table reconciliation](../../claims/X-fcc-spin-evidence.md).

The research verifier pin was `248067cfa4da20afa2d92c50c1670c1254aa2b9b`.
These are separate solver experiments with statistics and independent
Ewald energies from upstream `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be`.
They produce no scorecards. Keep Python assertions enabled. We used Python
3.12.16, NumPy 2.5.3, SciPy 1.18.1, JAX 0.8.3 CPU x64 and GCC 14.2.0 on a
shared AMD EPYC 9V74. Exact core-hours and memory peaks are unknown.
The two cells ran concurrently. Times in the reports include the actual
sampling and measurement loops on the indicated threads. Auxiliary
audits, compilation and Python startup are separate.

## Recompute from archived data

Use Bash in an empty directory. Set `INDEX` to the absolute path of the
research-index checkout. Resolve `UP` to the stated upstream revision
if the launcher has moved. Use separate working directories so stored
reports and inputs stay intact.

```sh
set -eu
python "$INDEX/verify.py" --pins
W="$INDEX/audit/gas-replica"
P="$INDEX/audit/gas-warm"
D="$INDEX/audit/gas-order"
R="$INDEX/audit/gas-refit"
A="$INDEX/audit/gas-transfer"
B="$INDEX/audit/bcc64"
UP=$(python "$INDEX/verify.py" --upstream --path)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=passive JAX_ENABLE_X64=true JAX_PLATFORMS=cpu
COMMON="$W:$P:$D:$R:$A:$B:$UP"
export PYTHONPATH="$COMMON"
mkdir bcc fcc
cp "$W"/bcc/{*.npz,native.json,parent-plan.json} bcc/
cp "$W"/fcc/{*.npz,native.json,probe.json} fcc/
(cd bcc && python "$W/parent_report.py" && cmp parent.json "$W/bcc/parent.json")
(cd fcc && python "$W/ratio_report.py" && python "$W/spin_count.py" &&
 python "$W/trajectory_report.py" && python "$W/long_report.py" &&
 python "$W/sensitivity_ratio.py" ratio &&
 python "$W/sensitivity_ratio.py" trajectory &&
 for k in ratio spin trajectory long ratio-sensitivity trajectory-sensitivity; do cmp "$k.json" "$W/fcc/$k.json"; done)
python "$W/test_replica.py"
python "$W/plot.py"  # optional, Matplotlib 3.10.8
```

The BCC files have one row per measured block, state and chain. Last axis
is local energy, log magnitude, Laplacian kinetic and gradient kinetic in
the [same units](../gas-order/REPLAY.md) as before. Relative signs are
separate. `ql` stores order and parent log at every block. The four files
per seed are consecutive segments. Only the two seeds have independent
launch banks. Each has 16 jittered then 16 uniform chains. Reorder by
start type for the pooled diagnostics. Hold each entire chain together
throughout the jackknife. The primary effect is the direct parent mean
minus the normalized trial mean with weights exp(2 Δlog). The optional
control subtracts a fixed multiple of the mean of signed ratio times
(trial energy − parent energy), with a fixed scale. It vanishes by
Hermiticity in equilibrium. It leaves the usual finite-sample ratio bias
and cannot establish equilibrium. The scale and slope come exclusively
from seed 1006404. No old observations enter the estimate.

For FCC each block has two arms, 40 cycles, then matched starts. Last
axis of `fields` is parent log, parent sign, trial log, trial sign. Scale
the signed ratio by the external [pilot](../gas-warm/fcc/fcc-plan.json).
Use upstream rank-split R-hat and bulk and tail ESS on chains × cycles.
The first pilot saves each proposed pair of labels, old and new parent
logs, log uniform and decision. Trajectory records store width, old and
proposal logs, log acceptance ratio, log uniform, decision and proposal
mean squared displacement. Means and shifts use whole paired starts.
[Resampling](sensitivity_ratio.py) uses 1,000 paired bootstrap replicates
at fixed times. Its ranges are descriptive because duplicated chains
affect the ESS diagnostic. No observations were dropped. Full temporary
position arrays are represented by SHA-256 hashes over their contiguous
bytes, with the selected examples saved separately.

The long experiment has one schedule on eight independent chains.
`long-launch.npz` stores the actual positions before and after relabeling.
Starting from each original spin arrangement, try 512 uniformly drawn
opposite-spin permutations. Use only moves that increase D in the first
four chains or decrease it in the last four. This deliberately biased
initialization precedes 128 fixed burn cycles, archived in `long-warm.npz`.
From the first burn move onward, use only the original Metropolis-corrected
updates. Compare start means with independent chain errors combined in
quadrature. Time-half differences use paired chains. The full 2,048 cycles
and their two halves are fixed ahead of time. Prefixes and deletions are
descriptive. The two stress positions maximize absolute signed departure
from one within each group.

## Sample again

Use the preceding variables in a new directory and set `OP` to a clone
containing both solver revisions. The [parent digests, source hashes and
compiler flags](../gas-transfer/REPLAY.md#sources) match those used here.
The host differs from the previous run. Check the local builds again.
The [BCC](bcc/native.json) and [FCC](fcc/native.json) reports include
the actual binary hashes and the independent x64 fixture errors. Fresh
builds or thread layouts can produce different trajectories. Never use
a binary hash from another machine to bypass these checks.

| Frozen file | SHA-256 |
|---|---|
| #457 parent | `49f5be3716f8c7b552a0907a7cf079dc174262774ff622019a40e1e0229278f2` |
| [Joint](../gas-refit/bcc/joint.npz) | `27afc17dc88e7b4f594a2b9eec1c93cdda3edbe38009fa582688e89408e807a2` |
| #465 parent | `6f1ba2721ba9b33ed841568d544aaa950d3eecb64aace632cc487d7e8aad7877` |
| [Robust](../gas-order/fcc/robust.npz) | `8a38b3321f2b19c568fc51a9767aea43f82e4325f49f9941dc22ad6d0766e243` |

```sh
ROOT="$PWD"
mkdir rounds spin br5 fr5
git -C "$OP" archive b306f836d7622e4bc3d12b12e902d76e3b115b98:qmbl-gas-rounds | tar -C rounds -xf -
git -C "$OP" archive fd7178a152b83c17c43a4a326c3a6a4b5c7e6a7b:qmbl-gas-rounds-spin | tar -C spin -xf -
export XLA_FLAGS=--xla_cpu_multi_thread_eigen=false
cd "$ROOT/br5"
export PYTHONPATH="$ROOT/rounds/train:$ROOT/rounds:$COMMON"
cp "$R"/bcc/{train100.json,check-joint.json,joint.npz,matched.npz,motion.npz} .
OMP_NUM_THREADS=1 python "$W/native.py" bcc
python "$W/pilot_parent.py"
OMP_NUM_THREADS=5 python -u "$W/replicate.py"
python "$W/parent_report.py"
OMP_NUM_THREADS=1 python "$W/stress.py" bcc --select

cd "$ROOT/fr5"
export PYTHONPATH="$ROOT/spin/train:$ROOT/spin:$COMMON"
cp "$D"/fcc/{models.json,numerics.json,ordinary.npz,robust.npz} .
OMP_NUM_THREADS=4 python "$A/probe136.py" >probe.json
OMP_NUM_THREADS=1 python "$W/native.py" fcc
OMP_NUM_THREADS=4 python -u "$W/ratio_pilot.py"
python "$W/ratio_report.py"
python "$W/spin_count.py" --select
OMP_NUM_THREADS=1 python "$W/stress.py" fcc --select
python "$W/sensitivity_ratio.py" ratio
OMP_NUM_THREADS=4 python -u "$W/trajectory_pilot.py"
python "$W/trajectory_report.py" --select
OMP_NUM_THREADS=1 python "$W/stress.py" trajectory
python "$W/sensitivity_ratio.py" trajectory
OMP_NUM_THREADS=8 python -u "$W/long_swap.py"
python "$W/long_report.py" --select
OMP_NUM_THREADS=1 python "$W/stress.py" long
```

To recheck only the selected positions, use the compact directories,
add the corresponding frozen models and solver paths, then run
`stress.py` without `--select`. BCC checks signs, logs, gradients, both
kinetic forms, potential and total against the packaged JAX state and
independent Ewald calculation. FCC checks the most extreme signed ratio
in each arm plus both sides of an accepted and rejected exchange. The
separate FCC native qualification already checks the energy on previous
stress positions. No energy comparison is inferred from a ratio check.

## Six historical comparisons

In a disposable checkout at `d36d93ec2aa2e0b6e5e64df8b80a04bb5a03a61c`,
copy [snapshot.py](snapshot.py) to `audit/gas-replica/` and run it from
the repository root. It verifies the exact cell, PR, original value and
fresh estimate against Claude's two logs and rebuilds the six progress
rows from the existing listed targets. It redraws RESULTS and the two
gain charts. The HEG3D median changes from 0.51% to 0.5% in the README.
The rest of the map keeps its original snapshot date. For future full
updates follow [data/README.md](../../data/README.md).

## Packaged closing memory

[Draft #31](https://github.com/jjoshua2/verifier/pull/31) runs in isolation.
The script verifies the three fixture hashes and draft SHA. It tests a
synthetic nested cgroup limit, then overrides only the reported available
memory in this one process. The resulting 256 MiB scratch target uses
the normal 50% share. An unsplit XLA estimate is compiled but never
executed at the two large shapes. The oracle is one ordinary 16-row call.

```sh
# V is a clean detached jjoshua2/verifier checkout at 02ff2c1d20aae5bf23eedd6d2d99a598130bb5a5.
# OP also contains the following benchmark revision.
sha=37437346e2616960fd8d894b0201b7665a86f4bd
dir=research/heg3d-fcc/claude-q15
mkdir -p y184/{pkg,params,cmp}
cd y184
for name in pkg/state.py params/h184b_80.npz cmp/184b_80.npz; do
  git -C "$OP" show "$sha:$dir/$name" > "$name"
done
PYTHONPATH="$V" OMP_NUM_THREADS=1 XLA_FLAGS=--xla_cpu_multi_thread_eigen=false \
  taskset -c 0,8 python "$W/closing.py"
```

Choose two available cores on other machines. Peak RSS uses Linux KiB.
The [timed outputs](closing.json) describe this shared host only.
