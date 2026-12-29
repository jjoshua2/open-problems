# Replay the transfer comparisons

Use the [1.4-bohr environment](../hchain-transfer-14/README.md) with Python 3.12, PySCF 2.15.0, block2 0.5.4 and the same pinned chemistry helpers. For R=1 use the [previous setup](../hchain-320/REPLAY.md). The native sweep uses the scheduling interface of that block2 release. The committed CSVs need only the standard library to regenerate. Start in this directory in a working copy with the sibling research directories available.

```sh
set -e
HERE=$PWD
H=$(realpath ../hchain-102-multiplets)
U=$(realpath ../hchain-256)
R=$(realpath ../hchain-transfer-14)
P=$(realpath ../hchain-320)
SUPPORT=$(realpath ../hchain-p200-support)
export PYTHONPATH="$HERE:$H:$U:$P:$R:$SUPPORT:$(realpath ../../verifier)${PYTHONPATH:+:$PYTHONPATH}"
export OMP_WAIT_POLICY=PASSIVE MKL_DYNAMIC=FALSE MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python plan.py
python sine320.py plan
python test_budget.py
python summarize.py
python shape.py
python test_records.py
```

Use separate scratch directories for each length and spacing. Do not mix states with identical tags across cells. Run CPU-intensive stages one at a time if RAM is limited. The logged wall times reflect different amounts of concurrent work. Different thread counts, reductions or choices in nearly degenerate subspaces can give slightly different tensors. Only use archives from a trusted source.

The last test reads the supplied compressed states and their manifests. It checks the part hashes and streams each complete archive in memory, so assembly on disk is optional until you want to extract a checkpoint.

## Both 1.4-bohr cells

As in the [previous study](../hchain-transfer-14/README.md), prepare the original integrals and tight operator in the working directory for each cell. These calculations reused those caches. To rebuild them from a clean tree, run `python ../integrals.py` and `python ../run_cell.py prepare` from each numbered directory under R, with `run/tmp` available. H70 originally used the full integral builder, which [matched all entries](../hchain-transfer-14/70/check.log) in the slab expansion. The new loose build filters one slab at a time. Its discarded absolute sums and term counts match those of the earlier growth operators.

```sh
for n in 70 102
do
  (
    cd "$R/$n"
    sha256sum -c SHA256SUMS
    export NT=3 OMP_NUM_THREADS=3 MPSDIR=run/expand
    if [ "$n" = 102 ]
    then
      export NT=4 OMP_NUM_THREADS=4
    fi
    mkdir "$MPSDIR"
    tar -xJf FINAL.tar.xz -C "$MPSDIR"
    python "$HERE/sweep.py" build
    for tag in F A S
    do
      python "$HERE/sweep.py" "$tag"
    done
    if [ "$n" = 70 ]
    then
      python ../run_cell.py score FINAL F A S ALIGNED
    else
      python ../run_cell.py score FINAL F A S
    fi
    for tag in FINAL F A S
    do
      NT=1 OMP_NUM_THREADS=1 python "$HERE/profile_state.py" "$MPSDIR" "$tag" --samples 1024
    done
  )
done
```

The initial attempt at F on H70 stopped before any sweep because the loaded center was at site zero. The driver now aligns it to the right before starting each backward sweep on H70. The stored [ALIGNED control](70/score.log) agrees with FINAL within 3 × 10⁻¹³ Ha total. H102 already had its center at the right end. Both transfer sweeps and direct evaluations use fresh copies of their source tensors.

## Extra 1.8-bohr test

Use a fresh work directory with only [the fixed instance](70-r18/instance.json). This test changes the Hamiltonian, keeping the local occupations and spin labels of H70 at 1.4 bohr as a warm start. The shared START is optimized before any of the three comparison arms.

```sh
mkdir trial18
cp 70-r18/instance.json trial18/
(
  cd trial18
  export MPSDIR=run/expand NT=4 OMP_NUM_THREADS=4
  mkdir -p "$MPSDIR"
  tar -xJf "$R/70/FINAL.tar.xz" -C "$MPSDIR"
  OMP_NUM_THREADS=2 python "$HERE/prepare18.py"
  for stage in start F A S operator
  do
    python "$HERE/extra.py" "$stage"
  done
  python "$HERE/extra.py" score START F A S
  for tag in START F A S
  do
    NT=1 OMP_NUM_THREADS=1 python "$HERE/profile_state.py" "$MPSDIR" "$tag" --samples 1024
  done
)
```

## The 320-scale checks on H102 at one bohr

Join and validate the previous P320 and G320 archives and prepare the one-bohr caches as in [the prior experiment](../hchain-320/REPLAY.md). Reproduce its U320 flat continuation, which is needed as a control for HU320. These runs used the original U320 and G320 tensors. Use an empty working directory for each test. A replay can use the existing `run/transfer` directory containing U320 and G320 after the prior reproduction, or copy only the named states into fresh scratch space.

```sh
(
  cd "$H"
  export NT=5 OMP_NUM_THREADS=5 MPSDIR=run/transfer
  for tag in G320 U320
  do
    python "$HERE/sweep.py" "$tag"
    NT=1 OMP_NUM_THREADS=1 python "$HERE/profile_state.py" "$MPSDIR" "H$tag" --samples 1024
  done
  export NT=4 OMP_NUM_THREADS=4 MPSDIR=run/sine
  mkdir "$MPSDIR"
  tar -xJf "$P/P320.tar.xz" -C "$MPSDIR"
  python "$HERE/sine320.py" grow
  python tight.py S320
  NT=1 OMP_NUM_THREADS=1 python "$HERE/profile_state.py" "$MPSDIR" S320 --samples 1024
  NT=8 OMP_NUM_THREADS=8 python "$HERE/sweep.py" S320
  NT=1 OMP_NUM_THREADS=1 python "$HERE/profile_state.py" "$MPSDIR" HS320 --samples 1024
)
```

Only compare S320 against U320 and G320 **before** the additional sweep. For the [follow-up](POLISH.md) compare HS320 to HG320 and HU320 after the extra tight single-site sweep. Include the actual peaks of 379 and 375 when comparing to a hard cap of 320. The S320 continuation used eight threads and the other two used five.

## Archive checks

The [packer](pack.py) takes a directory containing block2 files, an internal tag and the site count. It opens a new archive in the current directory, compares every member with the input, and splits archives larger than 9 MiB into byte slices. Its standard output is the hash manifest. For example, from an empty output directory use `python "$HERE/pack.py" "$R/70/run/expand" S 70`. To use supplied files, verify their corresponding manifests before loading. For a split file verify each part first, then join the parts in numerical order and verify the assembled archive.

```sh
(cd "$HERE/70" && sha256sum -c S.sha256)
(
  cd "$HERE/102"
  grep 'part' S.sha256 | sha256sum -c -
  cat S.tar.xz.part* > S.tar.xz
  sha256sum -c S.sha256
)
for n in 70 102
do
  (
    cd "$R/$n"
    export NT=3 OMP_NUM_THREADS=3 MPSDIR=run/reload-S
    mkdir "$MPSDIR"
    tar -xJf "$HERE/$n/S.tar.xz" -C "$MPSDIR"
    python ../run_cell.py score S
  )
done
```

Profile checks expand spin projections on private copies. They compare all per-site sizes against independent predictions from the sector counts, check normalization and total spin, draw 1,024 balanced configurations at seed 1947 and check probabilities by reverse contraction. These are deterministic energy and sampling diagnostics. They do not evaluate sampled local energies or test scorer mixing.

For the 1.8-bohr archive and its sensitivity check, reuse the instance and computed caches in trial18. For the one-bohr HG320 and HS320 states, use H and the independent tighter operator described in [the 320 replay](../hchain-320/REPLAY.md). The 1.8-bohr instance file here omits the original coverage metadata as well as the rows. Only its defining fields enter the calculations.

```sh
(cd "$HERE/70-r18" && sha256sum -c A.sha256)
(
  cd trial18
  export NT=3 OMP_NUM_THREADS=3 MPSDIR=run/reload-A
  mkdir "$MPSDIR"
  tar -xJf "$HERE/70-r18/A.tar.xz" -C "$MPSDIR"
  python "$HERE/extra.py" score A
  NT=4 OMP_NUM_THREADS=4 MPSDIR=run/expand python "$HERE/extra.py" repeat F A S
)
(
  cd "$HERE/one"
  grep 'part' HG320.sha256 | sha256sum -c -
  cat HG320.tar.xz.part* > HG320.tar.xz
  sha256sum -c HG320.sha256
)
(
  cd "$H"
  export NT=3 OMP_NUM_THREADS=3 MPSDIR=run/reload-HG320
  mkdir "$MPSDIR"
  tar -xJf "$HERE/one/HG320.tar.xz" -C "$MPSDIR"
  python tight.py HG320
  python "$P/precision.py" HG320
)
(
  cd "$HERE/one"
  grep 'part' HS320.sha256 | sha256sum -c -
  cat HS320.tar.xz.part* > HS320.tar.xz
  sha256sum -c HS320.sha256
)
(
  cd "$H"
  export NT=4 OMP_NUM_THREADS=4 MPSDIR=run/reload-HS320
  mkdir "$MPSDIR"
  tar -xJf "$HERE/one/HS320.tar.xz" -C "$MPSDIR"
  python tight.py HS320
  python "$P/precision.py" HS320
)
```

For the one-bohr signed amplitude check, switch to [the JAX export environment](../hchain-320/EXACT.md) and use the updated packer in P. Run the following commands with the environment above and JAX installed. The raw archive has the native center layout. The loader normalizes the final tensor fusion on a temporary copy before expanding spin projections.

```sh
(
  cd "$P"
  export NT=1 OMP_NUM_THREADS=1
  python pack_exact.py "$H/run/reload-HG320" HG320 outHG
  python audit_exact.py outHG "$H/instance.json"
  python pack_exact.py "$H/run/reload-HS320" HS320 outHS
  python audit_exact.py outHS "$H/instance.json"
)
```

The first S320 process was stopped during initialization because overlapping large jobs put memory under pressure. No sweep or interim score was used. It restarted from the same P320 archive once both HG320 checks were finished. The replay commands run these steps sequentially.
