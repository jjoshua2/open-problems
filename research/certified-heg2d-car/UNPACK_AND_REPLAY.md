All frozen files, including credited original radial witness, negative screen logs, source metadata and prior certified floors, are in three binary parts. Concatenate in alphabetical order, verify SHA256, then extract into a fresh directory:

```sh
cat proofs.tar.gz.part?? > /tmp/heg2d_car_proofs.tar.gz
printf '%s  %s\n' 82bf8a44ca9c4525472081bbc4820b67c285d55625c3c8c8bb664a3b06d37f25 /tmp/heg2d_car_proofs.tar.gz | sha256sum -c -
mkdir -p /tmp/heg2d-car-replay; cd /tmp/heg2d-car-replay
tar -xzf /tmp/heg2d_car_proofs.tar.gz
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 python run.py > replay.log
python audit_erfc.py
```
Independent 2026-12-24 root replay of all 64 selected rational parameter cases found identical strongest rational floors on all 59 successful official square rows and the same 10 no-improvement square cases. Compare maxima of lower_rational per id from freshly produced `replay.log` with `registry.json` and `prior.json`. Maximum actual outward row norm 0.9995996200651188 (<1); max reciprocal tail 5.368462276364206e-19. 124 exact rational erfc comparisons and 140 high-precision controls passed. Original witness hashes verified; each archived Git binary blob SHA matched its local Git object SHA. Finite-cell proof attribution: detochenko #350635 and overlap strengthening #352629; 2D Fourier and finite adaptation are original here. No formal Lean or official QMBL acceptance.