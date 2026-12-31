# Restore both frozen recursive residual-balancing stages
Both archives together restore original author files and the shared source, exact geometry/q/X and immutable previous accepted tables. Stage-local links deliberately reference shared files one directory above, avoiding duplication. Two stage factor streams are encoded losslessly in each stage as 73 up blocks plus 73 corresponding down-up blocks modulo 2^64; labels and shapes explicit. This is a storage-only encoding and makes no spin-exchange/scientific assumption. No stage-to-stage delta used. Separate full residual TSVs in residual archive, no data omission. Actual factor bit patterns checked on reconstruction; no eigen solve or factorization required.

Concatenate numbered part files in lex order separately; verify PARTS.sha256 and ARCHIVE.sha256. Extract both tar.xz archives into same empty directory. Then:
```
sha256sum -c INCLUDED.sha256
sha256sum -c RESIDUAL.sha256
python restore-factors.py
sha256sum -c FACTOR.sha256
sha256sum -c SHA256SUMS
sha256sum -c PRELOCK.sha256
for s in A B; do (cd "$s"; sha256sum -c SHA256SUMS; sha256sum -c TARGETS.sha256); done
```
Root original manifest SHA95f771fc4037fdaeda517048c35c449f8040b9dff346c2048116c0ee0e1c25ff. Stage A original manifest a8bbe997623ff459e8e48babdb948e5dca0c00f15953d9cea25f6a9ecb56b12b; stage B d3467ab06b21b33a366dc53c424058719069dc593e4d43497423ac35634c6978. Previous correlated certificate is immutable prior premise; archive essential SHA2318ef057ed9d0378b9b3080fdd702fe4e0ee60f19e7084637a3e791553dfe32 and residual SHAfb7d86d4e359b1eef81bf1ea6efb01e2072b3458eecd06258224baa7b46668d3. Original previous manifest aa2dec23ba880357468083b9452486106388781f459d5773f51079b7e132cd64, present as parent-correlated-SHA256SUMS. Both actual complete stage numerical proposal hex and fixed targets, exact rational modified diagonals/midpoints, full R/F equality and canonical all-row SHA receipts plus exact source generation, accepted eps tables, min/gain and all residual rows included. No new scientific trial or proof rerun used for archive.
