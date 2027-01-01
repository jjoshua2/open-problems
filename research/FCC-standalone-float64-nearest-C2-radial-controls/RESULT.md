# Standalone FCC binary64 nearest geometry and capped radial derivative controls: independent PASS

Two separately authored and executed generic checkers, plus independent source review and frozen receipt review, passed the locked v2 and final addendum. This does **not** execute a QMBL wavefunction or production JAX/C++ kernel, score a record, or change queued entries.

- All **2,695** named generic cases passed exact FCC translation parity, nearest/second-distinct geometry, close-gap and cutoff handling, and scalar/vector normalized/physical first and second derivative checks with independently computed exact Fraction and directed 80-digit Decimal reference oracles.
- Source-corrected stable first-index rule uses exactly two largest absolute components; direct two-largest sum avoids invalid ties. Capped cubic radial functions and their first two radial derivatives vanish at true nearest-image tie/cutoff; derivatives at collisions are excluded.
- All 2,695 per-ID common and candidate digests match exactly across A/B; flags, integer half translations, raw operands and their byte representation match. 1,993 rows match all 142 candidate fields byte-for-byte; only 21 rows have numerical value disagreements (remaining byte differences include signed zeros). Maximum absolute candidate disagreement **3.3306690738754696e−16**, maximum independently checked reference interval distance **1.27156973054138e−13** across reported derivative groups. ULP metrics are diagnostic near zero, not blanket relative error guarantees.
- **2,130** transformation rows compare exact semantics: 1,530 exact orientations, 434 exact lattice translations, 166 represented-rounding translations. All exact transforms compare 130 directed tensor interval overlaps, rounded transforms use individually checked oracle rather than claiming exact covariance. 350,350 reference fields and 700,700 endpoints per lane were checked. The common/reference and candidate digests preserve per-ID evidence without serializing every Decimal endpoint; final receipt audit does not replay discarded endpoints.
- Fifteen actual focused rejections each (A 14 rows plus additional isolated ROUTE; B15), six fixed bank-A numerical finite-difference controls. Independent receipt audit checked all 72 exact Fraction distances for A FD and raw A/B stencil outputs; all gates pass. The witness that legacy abs>min can return invalid half-translation is separate from actual physical sampling.

| Metric | A | B |
|---|---:|---:|
| Inclusive wall | 16.599 s | 21.437 s |
| Native checker wall | 14.994 s | 20.817 s |
| Native RSS | 20,608 KiB | 20,352 KiB |
| Fixed raw records | 4,096,400 B | 4,096,400 B |
| Native exit | 0 | 0 |

One CPU each, no GPU, fixed original 120s/128MiB AS/64MiB RSS/16MiB scratch. Child cumulative observed HWM56,160,256 bytes includes native compiler. Outer sampled monitor saw wrapper-only RSS, not an independent aggregate peak meter; native self checks and child HWM observed below cap. Compile succeeded with C++17 explicit no-fast-math and no FMA contraction, isolated Python standard library. Independent source review SHA68b5b4c05d486a55b4a8712a1b41a195ada38019be5ec5f23f516e7152a04e87; independent frozen receipt review SHA05c06d1dd7a19ffb45ffb8000ca26520f32bd3b2cb60c43e3ce846d1a95c0edc. Original independent reviews and static HOLDs, corrected sources, all foreign public code pins, actual manifests and runtime receipt preserved. A FINAL f99e75063eeeb1adcb6fcd17b544cd39afedbe827f045ad2a5314c9f10ebd039; B FINAL8b42a336fcd95f3b1409553b7123946caa8bad821ecec263c26899e7d1262844. Common digest f72366dde2ba68c11a71c363db6c6af265a23c51618485d57c50ea1077850604, candidate c0bb331f1006cac43a26d26c35f162d17c8463bb94bdb9c712ddc0b872c1628f. Full frozen crosscompare SHA4e204465af983a360f7fc4380cf447265704c4389531ac7153b89dfa0596c.

## Full evidence archive and replay

Combined deterministic tar.gz 835,165 bytes, SHA256 e31b3da14705b9e28933fc6e4b963a850a8910c7683e527f1a306d79f31440e9. All **58** content entries restored and SHA verified, then exact PRELOCK/FINAL/ROOT-RUN-LOCK and frozen record comparison reproduced. Download and concatenate the following raw pieces (not separate gz streams):

- [part00](proof.tar.gz.part00) 400,000 bytes SHA256 efd50d4609595e8ea074c4a69a6e50e28e2668c3cd66e28787b668d21007881c
- [part01](proof.tar.gz.part01) 400,000 bytes SHA256 d9040b35691159726666c338cccadee3f065dc5dbad13cea7dbf611ba6f34009
- [part02](proof.tar.gz.part02) 35,165 bytes SHA256 9e513ab0f52c46dbf5944da5576d2a6faecab47809fd2e9a3670527b2404f8e4

```sh
cat proof.tar.gz.part00 proof.tar.gz.part01 proof.tar.gz.part02 > proof.tar.gz
sha256sum proof.tar.gz
mkdir proof && tar -xzf proof.tar.gz -C proof
cd proof
sha256sum -c ARCHIVE.sha256
python -I -B compare-frozen.py
```

To attempt a new authorized numerical replay use a fresh copy, remove only generated receipts/binary/authorization in that copy, preserve pinned source and manifests as original, use `root-run.py` for separate fresh actual compile/auth/caps. The frozen actual evidence here is already independently verified; no replay necessary to inspect the result.

## Disposition

This generic reliability improvement supports a future deliberately versioned production geometry fix. It does not demonstrate actual full-state finite-precision equivalence, local kinetic/total energy, sampler quality, record validity or an energy improvement. [Earlier exact mathematical a.e. equivalence proof](../FCC-Q15-legacy-stable-nearest-ae-equivalence/RESULT.md) is distinct. Existing submitted state hashes and Q15/Q25 ownership unchanged. No new official QMBL or LTS submission.
