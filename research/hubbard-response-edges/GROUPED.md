# Speeding up the 6×32 candidate without changing its amplitudes

**Recommendation.** Start the next measurement with the grouped two-position build. It uses the same weight file and the same two positions as the [adjacent sum](TWO.md). This is a research implementation. It has no full energy scorecard.

## What went wrong

A connected batch can have hundreds of rows differing by one electron hop from a shared parent configuration. The host can evaluate all of them with a single matrix rebuild and fast ratios if it recovers that parent. The original [shift host](https://github.com/jjoshua2/open-problems/blob/1a5ebc0d3ff9a1f08aafe648dc9be122e74bf2a9/research/hubbard-response/entry/6x16-shift-sum/fast_host.cpp) uses a three-row vote. Consecutive hops often share an endpoint. A chunk boundary can also put the original parent outside the chunk. A bad vote can force repeated fresh matrix builds. On a 920-row fixture the single #287 host built two matrices. The original two-term wrapper built 128 **for each position**, despite sharing the same weights.

## Why 17 rows suffice here

For a fixed spin, a given site has at most four distinct nearest-neighbor hops touching it in a given parent. Its occupation determines whether it is a source or a destination. Across both spins at most eight distinct neighboring configurations change the site's value. In **any 17 distinct** such rows the unchanged value therefore has at least nine votes at each site. This remains true with the diagonal parent included. The general count for two spins and maximum degree d is 4d+1 under these one-particle move assumptions.

[pack_grouped.py](pack_grouped.py) votes on the first 17 rows when available. It checks the filling and verifies that every row in the block is the same configuration or an allowed two-site change for the host. It still evaluates every input. No equality of amplitudes is assumed. Short, inconsistent or ill-conditioned blocks use the old recovery path. Duplicates or a mixture of parents can defeat the voting guarantee. A valid nearby parent can still be used for ratio evaluation. The independent check below covers the measured layouts only. Other move sets and further-neighbor models need their own argument.

## What changed in tests

* [Side by side](ab.log). The original and grouped two-term hosts processed the same 920 connected rows in one process, one thread, with a 64-row warm-up each. CPU time was 3.186 s and 0.305 s, respectively (**10.4×** on this input). Rebuilds per position dropped from 128 to 5. Every output was compared. Maximum absolute change in log magnitude was 9.20e-12 and there were zero phase differences.
* [A second batch](whole.log) of 1,830 rows needed 151 rebuilds per position before the change and [4 afterward](grouped-check.log). On the single-copy control the 920-row case instead went from [2](instrument.log) to 5. The gain depends on the layout of the connected rows. Grouping is not always faster.
* [Sixteen-parent energy check](grouped-check.log). Across 7,318 connected rows on 6×32 the grouped single and grouped pair took median 1.70 and 3.52 CPU seconds for one pass (three passes, one thread). Maximum absolute error against independently formed orbit energies was below 1.6e-14 per site for each. [Earlier timings](two-check.log) on this shared host varied substantially. Thread count, grouping and contention matter. No end-to-end speedup or verifier runtime is inferred.
* [6×16 transfer](transfer16.log). The same compiled kernel and the unchanged eight-term #225 wrapper and weights matched the signed orbit energy on four parents, 904 connected rows, to within 5.9e-15 per site. This is a correctness check only.
* [Isolated research verifier](logpsi-grouped.json). The grouped two-position host passed on 192 connected configurations, using the research-stable revision and instance pinned in [the original two-term check](TWO.md). The fresh references rebuild each neighbor's amplitude individually from the two translated configurations. The maximum log-magnitude difference was 5.97e-13. Phases agreed exactly. This checks the optimized branch separately from the 128-input test of the unmodified kernel. Input fixture SHA-256 `d081fe9c3d9783fa7db8cfc2fe9d850a1cffc261b3358107becccc893a85992d`.

The counters report full matrix builds, accepted chain advances and nearby evaluations. In the modified kernel a full build used to initialize a block is extra work independent of the nearby evaluation count. The entries of a counter row need not sum to the number of input rows.

## Recreate and check

Use a Linux environment with the [index requirements](../../VERIFICATION.md), g++, OpenMP, a NumPy wheel providing the ILP64 OpenBLAS symbols, and both archives in this study. Run from this folder. The builders fetch pinned files, verify SHA-256 and refuse to overwrite differing source files. To avoid unrelated rebuild costs, run the checks with one thread for the timing tests and keep the verifier's own environment for measurements.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 pack_grouped.py
bash build.sh
python3 check_grouped.py
python3 compare_grouped.py
python3 transfer16.py
python3 connected_ref.py
~~~

The wrapper has SHA-256 `4677ec429160454b44d18f02231b016a556e204b75aa319e8b82e470470740d2`, grouped C++ source `16667b67eb40cd67065080d419861b6b0bfe5abc8d4fd82aaaa10dccd6005866` and unchanged parameters `884d7033dbfe84c807f7465ef36f1ad617b793c7024495cff5750ffa1911126a`. The outputs are local to the checkout. The original PRs are untouched.

For a fresh measurement set INDEX to the absolute path of a pinned research-index checkout. Confirm the current 6×32 instance and references, then set INSTANCE to that JSON file. For the fixed-input check, [reference.py](reference.py) supplies the pinned instance used here. Choose new CHECK and OUT paths. Restore the intended measurement thread count before the pair. Keep all run artifacts, including warnings or failed runs.

~~~sh
python "$INDEX/verify.py" --pins
python "$INDEX/verify.py" logpsi-check --instance-file "$INSTANCE" \
  --state python:grouped-two/host_state.py:build --params grouped-two/state.npz \
  --configs connected_ref.npz --out "$CHECK"
python "$INDEX/verify.py" pair --instance-file "$INSTANCE" \
  --state python:grouped-two/host_state.py:build --params grouped-two/state.npz \
  --dir "$OUT"
~~~

First verify the pure adjacent sum against #287. The bounded step is a separate, more expensive experiment. A combined gain cannot be predicted by adding the two.
