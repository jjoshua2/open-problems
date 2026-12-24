All frozen local-only proof package files and exact dependency scripts are preserved in two binary parts. Each local Git object SHA matches the uploaded binary blob. Reassemble and verify:

```sh
cat proofs.tar.gz.part?? > /tmp/hub_coupling_proofs.tar.gz
printf '%s  %s\n' be16fc9b0a957abc479756e4fb104397fd021e3d1530869abd1ab43821c07b96 /tmp/hub_coupling_proofs.tar.gz | sha256sum -c -
mkdir -p /tmp/hub-coupling-proof; cd /tmp/hub-coupling-proof
tar -xzf /tmp/hub_coupling_proofs.tar.gz
cd lts_hubbard_coupling_transfer
sha256sum -c LOCAL_SHA256SUMS.txt
python validate_mapping.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python coupling_transfer.py --local-only
sha256sum -c LOCAL_SHA256SUMS.txt
```
Independent root replay 2026-12-24: all 10 manifest files passed. Fresh directory with the same pinned local dependencies regenerated 110-row CSV hash 55b3c843d641d787e085eeb564bbec5c4a38a1db35cd0176e53a5491f7b8b17d, 160/166 geometry checks, 110 strict gains, and independently verified the particle-hole map on 6272 exact integer Fock columns. Underlying original local U8 PSD witnesses were previously independently checked and archived under Hubbard HUB33-GF/GJ, HUB33 and density-transfer registry sections; this is transfer/combination, not a new eigenvalue solve. The archive carries the exact witness-source scripts, metadata, exclusions, and negative results. No official leaderboard acceptance.