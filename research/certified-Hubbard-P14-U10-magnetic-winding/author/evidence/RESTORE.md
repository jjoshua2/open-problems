# Reproduction of frozen actual P14 U10 magnetic winding author
Original complete local author packet SHA256SUMS SHA256 947b737f0031139780d9fe120c14c26c5a0f2f7d41477862ef9f38303508af81, immutable PRELOCK 4a02cc49165900d1e459c9bf913e1bb84f012d636d71441c9a4d6eb239bc9bed. Parent positive comparator author manifest e1d4afb83d56dfb0ebac9b794e6b77a967aca1014a8bc867f5d39d9bc2bceb68. source.json exact P14 U10 official Git96bded2281dd3ec6348ffb822007aebc56591a4c. Prior independent parent proof archived in research/certified-Hubbard-P14-U10-M0-diamagnetic-lower. Frozen source q and orbit data included here, not fetched dynamically.

This compact archive includes all exact inputs, code, original binary, original run receipts/fibers.tsv, original raw result, original source/parent manifests and exact SHA256 of every raw output. The six large arrays are omitted **from this compact package only**: X-full.i64, q-full.i64, paths-u16le.bin, loads-u128le.bin, costs-u128le.bin, deltas-u128le.bin. Their full original bytes remain in the local frozen packet; remote upload of raw blobs is not implied. They can be regenerated deterministically and byte-compared against REGENERATE.sha256. All original manifest entries still refer to the original packet, not the subset.
 
## Restore instructions (fresh directory, Linux x86-64, Python3 + NumPy, g++ and GMP C++ dev headers)
1. Verify the archive SHA supplied externally and extract into a new writable directory. In the extracted evidence directory, run:
   sha256sum SHA256SUMS
   sha256sum -c INCLUDED.sha256
2. Keep original logs and receipts immutable by creating a new replay subdirectory or a scratch copy of the extracted evidence directory. For replay only, copy the original fibers.tsv to frozen-fibers.tsv.
3. Recompile the exact frozen C++ source if desired: g++ -O3 -o winding-rebuilt winding.cpp -lgmpxx -lgmp . The original binary winding is included for exact source-environment evidence. If using rebuilt binary, copy it to winding in the scratch copy only; output arrays are independent of executable hash.
4. Run the frozen commands under resource monitoring. Original run:
   python guard.py
   This uses CPU affinity 4,5 and 900s/1.5GiB/1GiB scratch guard. If these logical CPU IDs do not exist, adapt affinity only in scratch, keeping fixed 2-CPU, 900s, 1.5GiB cap. Reproduction direct commands also possible:
   python prepare.py
   export DEADLINE_MONOTONIC=$(python -c 'import time; print(time.monotonic()+900)')
   ./winding
   python score.py
   These are exact proof replays, not wavefunction optimization or new trial. No numerical solver.
5. sha256sum -c REGENERATE.sha256 . This compares exact expanded parent coefficients/actions, all loop sequences, all per-fiber edge loads/costs, directed deltas, raw minimum and final exact score. Original logs/resources and fibers.tsv final elapsed column need not be byte identical on other hardware. Check stable exact fiber fields by:
   cut -f1-6 frozen-fibers.tsv > frozen-fibers-exact.tsv
   cut -f1-6 fibers.tsv > replay-fibers-exact.tsv
   cmp frozen-fibers-exact.tsv replay-fibers-exact.tsv
6. Original full SHA256SUMS checks all original timing-dependent files only if they are not overwritten. To verify full original packet in situ (which retained all arrays), run sha256sum -c SHA256SUMS in that directory; this compact archive does not contain those raw array bytes before replay.

Binary layout: q-full.i64 and X-full.i64 little-endian signed int64 in increasing up-mask then down-mask combinations. Paths-u16le loop entries little-endian unsigned 16-bit edge IDs: spin family 0 then1, spectator rank 0..1000, start rank0..1000, 14 step IDs. Loads/costs-u128le: family then spectator then canonical edge ID (enumerated increasing same-spin mask, increasing right bond), unsigned little-endian 16 bytes. Deltas-u128le: family then spectator then start rank, unsigned little-endian 16-byte fixed-point coefficients with denominator 2^96. Original fiber receipts list family,spectator,used edge count,maximum exact cost,minimum delta numerator,maximum delta numerator,elapsed seconds.

No raw output array was regenerated for creation of this compact package; the original complete local manifest was checked without modifying original files. All proof/score/method statements are limited to this fixed actual signed physical lower; no new global upper or spin inference.
