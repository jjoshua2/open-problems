# Which H102 bonds need the extra multiplets?

With the one-bohr [P200 singlet](../hchain-102-multiplets/README.md) fixed, discarding all but the largest 90 multiplets at a single cut loses the most weight at the center. The outer ten cuts at either end together contribute just **0.304%** of the sum of the single-cut losses. The center has a strong odd–even difference. The loss at cut 51 is 15.21 parts per million, versus 11.68 on either neighbor.

![Schmidt losses and realized ranks along the H102 chain](cuts.svg)

The [initial comparison](https://github.com/jjoshua2/open-problems/blob/680052d8be84cdce8fd49cd078db1ef4179fd60d/research/hchain-256/ALLOCATION.md) asked whether moving slots from the outer bonds to the interior could retain a better state for the same storage. The three original arms show why the choice of cost matters. F90 requests up to 90 everywhere. A100 spends the same total squared-rank budget adaptively and A85 spends 85%. Neither improved energy at equal or smaller projected size. A100 had the best energy and exceeded the coefficient count by 1.33%. A85 saved 13.25% but lost another 1.02 µHa per atom.

The **exploratory** A97 schedule adjusts the planning budget to 97% after seeing the A100 size overrun. It saved **1.11%** of the projected coefficients, reduced the uncompressed tensor files by **2.06%**, and lowered energy by **5.127 µHa per atom** versus F90. It needs a higher peak rank. The adjusted comparison needs replication on a separate cell. A97 is useful for total storage, with no demonstrated gain at a fixed maximum bond dimension.

| Plan | Actual peak | Sum of squared ranks | Tensor bytes | Projected coefficients | 1 − fidelity (ppm) | Energy loss (µHa/atom) |
|---|---:|---:|---:|---:|---:|---:|
| F90 | 93 | 803,500 | 2,557,960 | 1,099,790 | 557.98 | 26.258 |
| A100 | 106 | 804,722 | 2,569,648 | 1,114,436 | 402.33 | 19.845 |
| A85 | 101 | 689,718 | 2,210,960 | 954,016 | 572.14 | 27.279 |
| A97 | 106 | 781,615 | 2,505,368 | 1,087,573 | 429.78 | 21.131 |

All energies are normalized stored-state contractions against the same tight MPO. The loss is relative to P200. Fidelity is the squared normalized overlap with that source. The spin-expanded contraction and the independent SU(2) contraction agree on squared norms within 10⁻¹³. See [initial profiles](profiles.json), [adjusted profile](profiles97.json), [initial contractions](compressed.log), [adjusted contraction](compressed97.log) and [plot source](plot_cuts.py). Each single-pass state still lies above the trained historical compressed estimate, whose loss from P200 is 14.871 µHa per atom. The underlying training, starting state and sector policy differ.

## Does the gain survive an optimization sweep?

Yes, on this comparison. In an exploratory follow-up, start from the two single-pass states F90 and A97, normalize the centers, and apply the same one-site sweep on the tight operator at each arm's realized peak. The sweep improves both energies while increasing both storage counts. Reapply the original local requests right to left, without recalculating the schedule, then evaluate the resulting states.

| Stage | Flat, Ha total | Adaptive, Ha total | Gain (µHa/atom) | Flat coefficients | Adaptive coefficients |
|---|---:|---:|---:|---:|---:|
| Direct compression | −34.7713297861 | −34.7718527519 | 5.127 | 1,099,790 | 1,087,573 |
| One-site sweep | −34.7724484143 | −34.7727555100 | 3.011 | 1,133,041 | 1,365,462 |
| Reapply both schedules | −34.7723971312 | −34.7726406376 | 2.387 | 1,091,984 | 1,085,339 |

The [recompressed adaptive state](RA97.tar.xz) reloads at **−0.340908241545 Ha/atom**, 1.464 µHa per atom below the archived D90 solver estimate. It uses 0.61% fewer projected coefficients and 1.51% fewer tensor bytes than the *matched recompressed control* with peak ranks of 106 and 93 respectively. The 97 in RA97 specifies the planning percentage. It is not a rank limit. The historical comparison does not control for rank, training, support or storage. The cost of building the P200 teacher is excluded from these storage comparisons.

Optimizing energy can reduce fidelity to P200. For instance the adjusted arm's infidelity grows from 430 to 1,189 ppm in the one-site sweep despite its better energy. This rules out treating overlap alone as an energy proxy along a refit. The measured energy gain narrows after each stage. Check a separate spacing with the same 97% rule before generalizing.

[Flat sweep](polF90.log) · [Adaptive sweep](polA97.log) · [Flat profile](PF90.json) · [Adaptive profile](PA97.json) · [Reapplied ranks](reapplied.csv) · [Sizes](reapplied.json) · [Energies](reapplied.log) · [Normalized reload](compact.log) · [Spin](spinRA97.json) · [Draws](drawRA97.json)

## How the schedule works

At each cut, contract the left and right norm matrices L and R in fixed charge and twice-spin-projection sectors. The squared Schmidt values are the eigenvalues of √L R √L. For each nonnegative twice-projection z, subtract the multiset at z+2 from that at z. Each spin-z/2 multiplet contributes once to that difference. Multiply its value by z+1 to get its complete weight. The code checks trace normalization and matching across spin projections. Matching repeated eigenvalues uses nearest-neighbor subtraction in float64. The [cut tables](P200-cuts.csv) also report the largest discrepancy per cut.

For a singlet with a cap of r whole multiplets, the sum of weights beyond the largest r is a necessary loss in squared fidelity at that single cut. This follows by projection onto the best invariant Schmidt subspace of the target. It is a statement about a reference state, independent of the Hamiltonian. The sum over cuts is only an allocation objective. Losses across different cuts overlap. The sequential truncation also changes later Schmidt values.

The flat plan requests up to 90 multiplets at every bond. The two initial adaptive plans spend 100% or 85% of its sum of squared requested ranks. Start each cut at one and give additional slots to the largest available next weight divided by 2r+1, the added square cost. Skip unaffordable slots. This is a greedy choice with integer costs. A global optimum is not assumed. Block2 can retain additional sectors or drop ranks during truncation. The rank column is measured from actual tensors by counting the zero or smallest positive twice-projection sector for each charge. The inactive side of the block2 metadata can still report 200. Actual coefficients count all entries in the spin-projected blocks. Tensor bytes count the 102 per-site SU(2) files only, excluding metadata and compression.

## Replay

Use the [one-bohr environment](README.md) with HERE and H defined as there. Store all output in fresh directories. Each of the two loops uses the same original archive, with the second loop running the exploratory adjustment separately.

```sh
cd "$H"
export NT=1 OMP_NUM_THREADS=1
for variant in initial adjusted
do
  export MPSDIR="run/$variant"
  mkdir -p "$MPSDIR"
  tar -xJf P200.tar.xz -C "$MPSDIR"
  extra=""
  if [ "$variant" = adjusted ]; then extra="--adjusted"; fi
  for phase in plan truncate profile measure
  do
    python "$HERE/allocate.py" "$phase" $extra
  done
  mv caps.csv realized.csv profiles.json "$MPSDIR/"
done
python "$HERE/cuts.py" run/initial P200
python "$HERE/cuts.py" run/restore256 P256
# Optional L200 diagnostic if its two-site predecessor has been rebuilt.
# python "$HERE/cuts.py" run/next L200
```

The outputs for the second loop have the suffix 97 in this archive. [assess.py](assess.py) recomputes the comparisons from the stored logs. An initial check that required every stored rank to be at most the requested cap failed on the flat arm. The updated audit records both [requested](caps.csv) and [realized](realized.csv) ranks and the observed extrema of their differences. All compressed states were evaluated with the measured norm in the denominator.

After the two directories above exist, run the following follow-up. The profile step runs in a separate directory to avoid overwriting the original reports. All MPO measurements must run from H with its matching integral cache. A first measurement launched in the profile directory stopped because it could not find the cache.

```sh
export MPSDIR="$H/run/cutsopt"
mkdir -p "$MPSDIR" run/round-profile
cp run/initial/*F90* run/adjusted/*A97* "$MPSDIR/"
tar -xJf P200.tar.xz -C "$MPSDIR"
for tag in F90 A97
do
  NT=2 OMP_NUM_THREADS=2 python "$HERE/polish_cuts.py" "$tag"
  python "$HERE/postprofile.py" "P$tag"
done
python "$HERE/reapply.py" truncate
(cd run/round-profile && python "$HERE/reapply.py" profile)
NT=2 OMP_NUM_THREADS=2 python "$HERE/reapply.py" measure
mkdir -p run/compact
cp "$MPSDIR"/RA97-mps_info.bin "$MPSDIR"/F.MPS.RA97.* "$MPSDIR"/F.MPS.INFO.RA97.* run/compact/
MPSDIR=run/compact python "$HERE/save_compact.py"
```

To check the distributed compact state alone, use `grep RA97 PARTS.sha | sha256sum -c -` in HERE, unpack `RA97.tar.xz` into a clean directory, and follow the P256 verification commands with tag RA97 and that directory. The direct-draw check used 1,024 samples and seed 1947. Its structural path fraction matches P200's 1.31434%. No sampler or energy qualification follows from the DMRG result.
