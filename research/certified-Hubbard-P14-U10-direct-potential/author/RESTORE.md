# Restore frozen direct potential NONWIN proof
Both archives restore all original author files, shared exact geometry/q/X, immutable previous accepted tables and exact current source. Actual factor stream encoded losslessly as 73 up blocks plus 73 matching down−up blocks modulo 2^64; labels and shapes explicit. This storage-only codec does not assume spin exchange or any physics identity. Actual exact integer factor bit patterns are checked on reconstruction; no eigensolver or factorization required. Separate full residual TSV in residual archive.
Concatenate fixed numbered parts in lex order separately; check PARTS.sha256 and ARCHIVE.sha256 before extraction. Extract both tar.xz archives into the same empty directory. Then:
```
sha256sum -c INCLUDED.sha256
sha256sum -c RESIDUAL.sha256
python restore-factors.py
sha256sum -c FACTOR.sha256
sha256sum -c SHA256SUMS
sha256sum -c PRELOCK.sha256
sha256sum -c V-FROZEN.sha256
sha256sum -c TARGETS.sha256
```
Original root manifest SHA6c04c02c766b35e65b4d0f00c0866859a835309cd78983887c6645daf3a4223b; final V freeze8bbb058123caeef292280da336b479504610d33cb58da5a1e8f92ec08467dce7; exact signed targets8fb69517f9d9b7133ef975bb6f2606249c240e496dab757d125e147beeb389ad. Prior recursive full proof archive essential SHAe6e309cf530dfb867083aa6b71ea278064786437933efd62b90e1c6ce530ce07, residual SHA0a15d5e82478491b8582547bd2cdb97faf0ac43f392fe4a13a1b675cf2885f60. Parent original manifest95f771fc4037fdaeda517048c35c449f8040b9dff346c2048116c0ee0e1c25ff included as parent-recursive-SHA256SUMS. All eight raw round eigenvectors, numerical labels/hex/norm/matrix hashes, exact rational or numerical midpoint inputs and all density/step/tick arrays are included, as are the sole final V (orbit/full) and all signed final targets (including four negative). All 146 exact shifted certificates passed, but final bound worse than parent, so no new lower. No new scientific or numerical evaluation for archive.
