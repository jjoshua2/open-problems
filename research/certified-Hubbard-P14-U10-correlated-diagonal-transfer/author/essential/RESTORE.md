# Restore frozen correlated diagonal-transfer proof (no new proposal)
Both archives contain the original author files verbatim except the factor stream encoded losslessly in two arrays (73 up blocks plus 73 corresponding down-up blocks modulo 2^64) and the exact residual TSV in the separate residual archive. Labels and shapes are explicit. This is storage-only and makes no spin-exchange or scientific assumption. Original actual factor bit patterns SHA are checked by restore-factors.py; no eigensolver or factorization required.

Concatenate fixed numbered part files in lex order separately; check PARTS.sha256 and ARCHIVE.sha256 before extraction. Extract the essential and residual tar.xz archives into the same empty directory (each tar path is relative to its content root). Run:
```
sha256sum -c INCLUDED.sha256
sha256sum -c RESIDUAL.sha256
python restore-factors.py
sha256sum -c FACTOR.sha256
sha256sum -c SHA256SUMS
sha256sum -c PRELOCK.sha256
sha256sum -c TARGETS.sha256
```
The original manifest SHA is aa2dec23ba880357468083b9452486106388781f459d5773f51079b7e132cd64. This package includes expanded q/X, modified exact rational diagonal table, original parent q/map/separate old immutable proof manifest and exact adaptive d table/result, all F equality witnesses and canonical all-row numerator/denominator stream SHA (complete deterministic generation in potential.py), all actual numerical proposals, exact residual rows, and source/commands/receipts. Prior full proof of d is separately immutable; its factor archive has SHA f01f2d259131ff3549f95186bd12c466a764d40a07f09256ea4ed76aa3e59233 (parent original manifest 0ecaecde40b8c8b29aee75c193ebe0a10151db6af1af4c2e27809f9ce47c23c5). The archived parent certificate is required for the prior d>0 premise, not reproduced by a new numerical proposal here.
