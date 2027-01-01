# Complete lossless raw proof archives

Both archives are exact zstd-compressed tar files, including code, authenticated inputs, control/prelock logs, complete signed graph data, all momentum matrices, Bareiss minors or rational L/D factors, budgets, exact results and manifest receipts. Files shown separately for reading are byte-identical copies.

SHA256:
- author.tar.zst: 82a4ebcfb5ea40f5788bdd67385afd405a799d5e75f7fc62f9dea9cfc102321e (123623 bytes)
- peer.tar.zst: caebf132fe02a644fb5cbc39476349467d386efcb3e09fffd648feff3a536ffe (240115 bytes)

From a clean directory, place the two archives side by side. Verify the hashes, then:

```sh
mkdir tV_P16_V10_N3_jump_author
tar --zstd -xf author.tar.zst -C tV_P16_V10_N3_jump_author
tar --zstd -xf peer.tar.zst
(cd tV_P16_V10_N3_jump_author && sha256sum -c FINAL.sha256)
(cd tv_n3_fourier_peer_independent && sha256sum -c FINAL.sha256 && sha256sum -c PRECOMPARE.sha256 && sha256sum -c PRELOCK.sha256)
(cd tv_n3_fourier_peer_independent && python3 -B compare.py)
```

Run exact checkers in separate disposable copies if replaying target creation; frozen artifacts must remain unchanged. Author and peer original exact manifests and full restores were verified independently before publication. The comparison uses exact raw arrays, not reported rounded energies.
