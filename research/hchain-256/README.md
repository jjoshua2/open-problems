# H102 at one bohr, 256 multiplets

**Research only.** The stored P256 singlet ([part 0](P256.tar.xz.part0), [part 1](P256.tar.xz.part1)) contracts to **−34.77406011545 Ha total** or **−0.340922157995 Ha per atom** in the open STO-6G chain. That is **0.509445 µHa per atom lower** than [P200](../hchain-102-multiplets/README.md). Compared with the historical K121 and compressed D90 solver estimates the gains are 5.084485 and 15.380818 µHa per atom. These are variational calculations with approximate Hamiltonian operators and finite sweeps. They establish neither an exact ground energy nor a sampled leaderboard result.

| State | Total Ha | Gain vs P200 (µHa/atom) |
|---|---:|---:|
| L200 | −34.774005808983 | −0.022972 |
| P200 | −34.774008152095 | 0 |
| L256 | −34.774059342930 | 0.501871 |
| P256 | −34.774060115449 | 0.509445 |

The growth run initialized at P200 and made three two-site sweeps at 256 multiplets. The last change was +8.51 × 10⁻⁸ Ha and the reported discarded weight was 7.96 × 10⁻⁸. The [training log](grow.log) uses a loose 1e−9 MPO. The table uses a separate expectation of the saved state with the [1e−17 MPO](contract.log). One [tight single-site sweep](polish.log) then added just 0.007574 µHa per atom. The loose energy is unsuitable as a substitute for the contracted value. The [earlier sensitivity check](../hchain-102-multiplets/results.csv) on L200 is context only. P256 has no 1e−18 repeat or rigorous numerical error bar.

## Which forecast worked?

The [frozen test](https://github.com/jjoshua2/open-problems/blob/4d2cdedb5ba3e938cfa9791c1aeef7b458fa9a67/research/hchain-256/FORECAST.md) compares **L256 with L200** before either extra single-site sweep. It uses p = 2.99757734 from two archived cheaper runs. A recent interval provides the scale for the adjusted forecast. The actual increment was 0.524843 µHa per atom.

| Predicted increment | µHa/atom | Absolute error |
|---|---:|---:|
| Original scale | 0.776117 | 0.251274 |
| Reset scale from L160 to L200 | 0.550402 | 0.025559 |
| No further gain | 0 | 0.524843 |

The original cumulative prediction against K121 was 5.986513. The observed gain at L256 was 5.076911. A large fraction of the miss was already present at L200. Local rescaling helped on the new one-bohr interval. It slightly worsened both [1.4-bohr incremental predictions](../hchain-transfer-14/README.md) at a smaller budget. Budget, spacing and initialization all differ. This is too little evidence for a universal correction.

## A smaller alternative

[Bond-dependent allocation](COMPRESSION.md) uses the original P200 state to compare local caps. The [normalized RA97 checkpoint](RA97.tar.xz), peak rank 106, costs 1,085,339 spin-projected coefficients. It beats its matched recompressed control by 2.387 µHa/atom with 0.61% fewer coefficients and a higher peak rank. The adjusted schedule is exploratory. Use P256 for the lowest energy of this set.

## Archive checks and remaining scoring issue

- The [reloaded archive](reload.log) matches the original total within 6 × 10⁻¹⁴ Ha. The [spin projection](spin256.json) gives 256 multiplets, 605 spin-projected states, norm squared within 10⁻¹⁴ of one and |⟨S²⟩| below 2 × 10⁻¹⁵.
- All [4,096 direct draws](draw256.json) were distinct, balanced and matched reverse contraction probabilities within relative error 1.14 × 10⁻¹³. Their purpose is to check amplitude sampling. No local energy was measured.
- [Squared overlap with P200](overlap256.csv) is 0.9999771656. The [Schmidt tail profile](P256-cuts.csv) peaks at the central cut for a 200-multiplet cap, where the single-cut discarded weight is 2.50 × 10⁻⁷. The ratio of the outermost ten cuts at each end to the sum over all cuts for a cap of 90 remains very small at 0.265%.
- Structural support rose to 2.157% of balanced strings. The [one-move count](reach256.txt) still excludes at least **83.35%** of uniform starts. P256 needs spin blocks up to width 78 and twice-spin offsets up to 5. The narrower [P200 adapter and its bridge experiments](../hchain-p200-support/README.md) cannot be applied unmodified. A future scoring attempt must also address the independent estimator's memory use and check the signed local energies.

## Reproduction

Use the same Python, block2 and chemistry environment as [the previous run](../hchain-102-multiplets/README.md). Reuse its H102 one-bohr integrals and 1e−17 operator or rebuild them in the **one-bohr** work directory as described there. These calculations used the original cache. The Hamiltonian includes nuclear repulsion.

```sh
# Start in the current directory in a working copy.
HERE=$PWD
H=$(realpath ../hchain-102-multiplets)
export PYTHONPATH="$H:$(realpath ../../verifier)"
export NT=3 OMP_NUM_THREADS=3 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE
python report.py
python assess.py
sha256sum -c PARTS.sha
cat P256.tar.xz.part0 P256.tar.xz.part1 > P256.tar.xz
sha256sum -c SHA256SUMS
(cd "$H" && sha256sum -c SHA256SUMS)
cd "$H"
mkdir -p run/restore256 run/up256
tar -xJf "$HERE/P256.tar.xz" -C run/restore256
tar -xJf P200.tar.xz -C run/up256
OMP_NUM_THREADS=1 python spin_check.py run/restore256 P256
OMP_NUM_THREADS=1 python born.py run/restore256 P256 --count 4096 --seed 1947
# To rebuild the cache before scoring in a fresh tree use python build.py
MPSDIR=run/restore256 python tight.py P256
```

For training, start from the unpacked P200. Use separate scratch directories for new outputs. The first attempt to build the loose Hamiltonian with the original dense masking routine was killed with exit code 137 before the first sweep. [continue_run.py](continue_run.py) uses the same 1e−11 integral threshold one slab at a time. Orbital symmetry labels are all trivial. It checks the dropped absolute sum against the old run and the operator has the same 1,802,807 terms. The tight scoring operator is unchanged.

```sh
export MPSDIR=run/up256
python "$HERE/continue_run.py" grow
python tight.py L256
python "$HERE/continue_run.py" polish
OMP_NUM_THREADS=1 python layout.py run/up256 P256 run/norm256
python archive.py run/norm256 P256
```

The archived P256 uses the normalized fusion layout on a private copy. It is a block2 research checkpoint. A package written for P200 can assume smaller sector dimensions and should refuse incompatible tensors. The archive has no paired scorer measurements or Monte Carlo standard error.

The two archive parts are byte slices of a single xz file, split after 9 MiB to fit the upload transport. Check both [part hashes](PARTS.sha) and the [assembled hash](SHA256SUMS). To redo the extra diagnostics from H, use the same unpacked directories as above.

```sh
OMP_NUM_THREADS=1 python overlap.py run/up256 P200 run/restore256 P256
OMP_NUM_THREADS=1 python "$HERE/cuts.py" run/restore256 P256
OMP_NUM_THREADS=1 python "$HERE/../hchain-p200-support/reach.py" run/restore256 P256
```
