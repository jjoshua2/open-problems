# Reproducing the one-bohr runs

Use a checkout containing this directory and the three sibling H102 studies. Use [the original Python and block2 environment](../hchain-102-multiplets/README.md) and trusted checkpoints. The two native scheduling scripts use the internal solver interface of block2 0.5.4. Start in this directory. Run the shell examples in the same shell. Give each experiment its own empty scratch directory. With limited RAM run the stages serially. When changing threads, change both NT and OMP_NUM_THREADS. Keep BLAS at one thread.

```sh
set -e
HERE=$PWD
H=$(realpath ../hchain-102-multiplets)
U=$(realpath ../hchain-256)
S=$(realpath ../hchain-p200-support)
export PYTHONPATH="$HERE:$H:$U:$S:$(realpath ../../verifier)${PYTHONPATH:+:$PYTHONPATH}"
export NT=3 OMP_NUM_THREADS=3 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE
# These checks use the committed text records and NumPy.
python test_dp.py
python results.py
python ranks.py
python test_records.py
sha256sum -c PARTS.sha
cat P320.tar.xz.part* > P320.tar.xz
cat G320.tar.xz.part* > G320.tar.xz
sha256sum -c SHA256SUMS
(cd "$U" && sha256sum -c PARTS.sha && cat P256.tar.xz.part* > P256.tar.xz && sha256sum -c SHA256SUMS)
cd "$H"
mkdir -p run/restore320 run/restore256
tar -xJf "$HERE/P320.tar.xz" -C run/restore320
tar -xJf "$U/P256.tar.xz" -C run/restore256
OMP_NUM_THREADS=1 python spin_check.py run/restore320 P320
OMP_NUM_THREADS=1 python born.py run/restore320 P320 --count 4096 --seed 1947
OMP_NUM_THREADS=1 python overlap.py run/restore256 P256 run/restore320 P320
OMP_NUM_THREADS=1 python "$S/reach.py" run/restore320 P320
```

See [EXACT.md](EXACT.md) for the separate JAX export and signed test. The archives are concatenated byte slices of single compressed files. Never extract untrusted inputs. Archive checksums apply to the supplied files. Retraining with different thread counts or SVD tie breaking can change the tensors.

## Saved-state energies and original training

Use only the **one-bohr** working directory. In a clean tree generate the integrals with the original `python build.py` from H. Keep its instance and cache together. The first invocation of tight.py builds the 1e−17 operator if absent. The runs here reuse that cache including nuclear repulsion. The grow step starts from the [previous archive](../hchain-256/README.md) with five threads. In a serial replay evaluate L320 before polishing. Only compare the `STORED` rows. The other energies in the training logs can use different operators or intermediate tensors.

```sh
MPSDIR=run/restore320 python tight.py P320
export MPSDIR=run/up320 NT=5 OMP_NUM_THREADS=5
mkdir "$MPSDIR"
tar -xJf "$U/P256.tar.xz" -C "$MPSDIR"
python "$HERE/grow320.py" grow
NT=3 OMP_NUM_THREADS=3 python tight.py L320
python "$HERE/grow320.py" polish
OMP_NUM_THREADS=1 python layout.py "$MPSDIR" P320 run/norm320
python archive.py run/norm320 P320
```

The last two commands convert the last tensor's fusion convention on a private copy and create a new archive in H. The adaptive tests below use the supplied archives.

## Sensitivity to the operator

Rebuild the approximate Hamiltonian with thresholds of 1e−14 for integrals and 1e−18 for the MPO. The slab filter checks the discarded absolute sum against the original smaller-budget calculation. Reuse the new operator for both fixed states. Do not train with this operator for this comparison.

```sh
export NT=4 OMP_NUM_THREADS=4 MPSDIR=run/precision
mkdir "$MPSDIR"
tar -xJf "$U/P256.tar.xz" -C "$MPSDIR"
tar -xJf "$HERE/P320.tar.xz" -C "$MPSDIR"
python "$HERE/precision.py" build
python "$HERE/precision.py" P256
python "$HERE/precision.py" P320
```

## Compression and constrained optimization

The first two targets use the same 97% planner. The third uses a 90% squared-rank budget relative to P320, with a strict maximum of 320. Record all 101 ranks after compression. When projecting back onto a single site, the library can retain extra states on a move. A nominal flat request is therefore distinct from a measured peak. The constrained one-site refits normalize the center and enforce the per-bond limits inside the solver.

```sh
for b in 200 256 320
do
  src=P320
  archive="$HERE/P320.tar.xz"
  if [ "$b" = 200 ]
  then
    src=P256
    archive="$U/P256.tar.xz"
  fi
  export NT=3 OMP_NUM_THREADS=3 MPSDIR="run/high$b"
  mkdir "$MPSDIR"
  tar -xJf "$archive" -C "$MPSDIR"
  for stage in plan compress profile measure
  do
    python "$HERE/trial.py" "$stage" "$src" "$b"
  done
  if [ "$b" = 320 ]
  then
    continue
  fi
  export NT=4 OMP_NUM_THREADS=4
  for t in A$b F$b
  do
    python "$HERE/fit_caps.py" refit "$src" "$b" "$t"
    NT=1 OMP_NUM_THREADS=1 python "$HERE/trial.py" profile "$src" "$b" "H$t"
    python "$HERE/trial.py" measure "$src" "$b" "H$t"
  done
  export NT=2 OMP_NUM_THREADS=2 MPSDIR="run/cost$b"
  mkdir "$MPSDIR"
  cp "run/high$b/caps.csv" "$MPSDIR/"
  tar -xJf "$archive" -C "$MPSDIR"
  python "$HERE/sector_dp.py" "$src" "$b"
  for stage in compress profile measure
  do
    python "$HERE/trial.py" "$stage" "$src" "$b" "C$b"
  done
done
```

The direct 200 pair used two threads. Profiling computes a normalized squared overlap in spin projection. Measurement uses a separate process for normalized reduced-spin contraction. The C states have their own scratch directories. [SECTOR_COST.md](SECTOR_COST.md) gives the independent storage checks. For a quick repeat using frozen schedules, copy the corresponding caps.csv from b200, b256 or b320 and skip plan.

## Separate test at the measured flat size

The initial 320 comparison gave F320 a smaller realized size than A320. For a separate exploratory test, price the P320 prefixes at 99% of that measured F320 size. First finish the final iteration of the compression loop above.

```sh
export NT=2 OMP_NUM_THREADS=2 MPSDIR=run/cost320
mkdir "$MPSDIR"
cp run/high320/caps.csv run/high320/F320.json "$MPSDIR/"
tar -xJf "$HERE/P320.tar.xz" -C "$MPSDIR"
python "$HERE/sector_dp.py" P320 320
for stage in compress profile measure
do
  python "$HERE/trial.py" "$stage" P320 320 C320
done
```

## Testing the smaller profile in growth

Use the P320 profile and the A200 schedule generated above. Both arms start from the same P320 tensors. The saved G and U tags are separate from the working copy. Only the G arm has permission to exceed 320.

```sh
export NT=4 OMP_NUM_THREADS=4 MPSDIR=run/transfer
mkdir "$MPSDIR"
tar -xJf "$HERE/P320.tar.xz" -C "$MPSDIR"
python "$HERE/transfer.py" plan run/high256/P320.json run/high200/caps.csv
for t in G320 U320
do
  python "$HERE/transfer.py" "$t"
  NT=1 OMP_NUM_THREADS=1 python "$HERE/trial.py" profile P320 320 "$t"
  python "$HERE/trial.py" measure P320 320 "$t"
done
```

If reusing a scratch directory, first check that the original source and the caches are unchanged. Store the resulting logs separately from the supplied ones.

## Reload the adaptive archive

G320 denotes the transferred allocation at the 320 **storage scale**. Its peak is 375. The original training code saved its state with a two-site center. The spin and energy routines convert private working copies. Use a fresh directory when extracting. To recreate this archive after training, use `python "$HERE/pack_growth.py" run/transfer` from H.

```sh
export MPSDIR=run/restoreG NT=2 OMP_NUM_THREADS=2
mkdir "$MPSDIR"
tar -xJf "$HERE/G320.tar.xz" -C "$MPSDIR"
OMP_NUM_THREADS=1 python spin_check.py "$MPSDIR" G320
OMP_NUM_THREADS=1 python born.py "$MPSDIR" G320 --count 4096 --seed 1947
OMP_NUM_THREADS=1 python "$S/reach.py" "$MPSDIR" G320
python tight.py G320
# After building the sensitivity operator as above
NT=3 OMP_NUM_THREADS=3 python "$HERE/precision.py" G320
```
