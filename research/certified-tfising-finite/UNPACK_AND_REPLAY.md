All frozen witnesses and logs are included in the ten binary parts above, in alphabetical part order. To reproduce from a checkout of this directory:

```sh
cat proofs.tar.gz.part?? > /tmp/tfising_all_proofs.tar.gz
printf '%s  %s\n' 7d80c7d0d033ca47d80be01425716d4f77a74598a9f36098ddf983f5ae85793b /tmp/tfising_all_proofs.tar.gz | sha256sum -c -
mkdir -p /tmp/tfising-proof-replay
cd /tmp/tfising-proof-replay
tar -xzf /tmp/tfising_all_proofs.tar.gz
sha256sum -c SHA256SUMS
python -u chains.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u clusters.py verify
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u square_transfer.py verify
```
Independent root replay: all manifest files passed SHA256 first; all 110 clip PSD checks and five direct vector checks regenerated square_bounds.csv SHA256 5948d9efbf6e635086beb0dea2d088716de7fd21f83c2f966674d091152351d4. Each direct witness geometry and h independently matched pinned metadata. Chain replay regenerated chain_bounds.csv SHA256 4444424ad56b29bde6a035677444821114607ccd774f7fc0c1131a3b055237f3; independent 60-digit free-fermion formulas were within all seven rational intervals. These are finite Pauli energy lower bounds and exact-calibration enclosures, not accepted leaderboard records.
