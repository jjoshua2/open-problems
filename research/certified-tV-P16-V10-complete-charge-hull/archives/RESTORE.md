# Lossless raw author and independent peer/compare evidence

SHA256:
- author.tar.zst 17e60c9c49a9364b0696078a0b2c35c59415e5bf605adb8f691ba61ef6638b04 (238778 bytes)
- peer-and-comparison.tar.zst 165a056cfd711513e1a2c61d5c02e0a51b5a0d6af19e4a4bae35a0d03ce2bc18 (464287 bytes)

All original frozen files including signed physical graph, numerical proposals (proof only uses exact verification), exact matrices, Gram, determinant pivots, physical q/Hq, controls, prelocks, source bindings, results, peer PRECOMPARE and separate comparison are present. Both lossless restores have been verified. From a fresh temporary directory containing both archives:
```sh
mkdir tV_P16_V10_full_charge_hull_author
tar --zstd -xf author.tar.zst -C tV_P16_V10_full_charge_hull_author
tar --zstd -xf peer-and-comparison.tar.zst
(cd tV_P16_V10_full_charge_hull_author && sha256sum -c FINAL.sha256)
(cd tV_P16_V10_full_charge_hull_peer && sha256sum -c FINAL.sha256 && sha256sum -c PRECOMPARE.sha256)
(cd tV_P16_V10_full_charge_hull_comparison && sha256sum -c FINAL.sha256 && python3 -B compare.py && sha256sum -c FINAL.sha256)
```
The comparison script writes a deterministic identical COMPARE.json. Use a disposable restore; never modify the distributed original evidence.
