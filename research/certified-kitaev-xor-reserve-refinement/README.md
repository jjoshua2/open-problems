# Exact XOR reserve allocation: finite Kitaev flux count caps and cylinder floor

Author archive and independent proof PASS. Decode each part individually then concatenate bytes:
```sh
for f in part-0{0..5}.b64; do base64 -d "$f"; done > qmbl_kitaev_walsh_refine.tar.gz
sha256sum qmbl_kitaev_walsh_refine.tar.gz # a2b85c2010d5be8e15a6bfb660432721f22fac2a11d05775ad731851a1168a55
mkdir replay; tar -xzf qmbl_kitaev_walsh_refine.tar.gz -C replay
cd replay; sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python -B ../independent.py
```
Author verify.py normally writes exact result JSON in replay. Independent alternate BFS, Lagrange Hermite, meet-in-middle moments, exact dual norm trial and reserve/demand accounting all five principal rows match. See [audit](INDEPENDENT_AUDIT.md) and full archive for original source, prior higher-degree and timeboxed failures. Caps98 12/36, 242 24/100, 72 cylinder9/30. One cylinder strict lower raw floor−55.012960243, previous−55.023463596; open lower endpoints unchanged. Raw/4 physical total, /4N physical/site. No finite-temperature change, actual count equality, W-free or winding ground-order/phase/TDL claim. Prior geometry/projection and original authors credited.