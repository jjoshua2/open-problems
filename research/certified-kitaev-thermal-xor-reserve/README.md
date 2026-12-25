# Finite-temperature Kitaev XOR reserve transfer

Decode each part separately and concatenate; SHA256 124099d627298c4180389405e1027bf2559e0787f02f28147633acade1ca3b86. 
```sh
for f in part-0{0..7}.b64; do base64 -d "$f"; done > proof.tar.gz
sha256sum proof.tar.gz
mkdir replay; tar -xzf proof.tar.gz -C replay
cd replay; sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -B ../alternate.py
```
See [independent audit](INDEPENDENT_AUDIT.md) and author README in archive. All18 actual finite rows exact, no energy registry change or phase claim.