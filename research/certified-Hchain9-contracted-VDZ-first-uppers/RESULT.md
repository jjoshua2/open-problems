# Nine positive contracted cc-pVDZ hydrogen-chain first explicit variational uppers

**PASS: all nine fixed rows independently certified by both directed proof implementations.** These are finite literal named-basis variational upper bounds, not sampled leaderboard records, exact ground-state energies, or bulk claims.

The new method extends the earlier single-primitive alternating-spin Gaussian determinant to a **genuine normalized positive contracted basis orbital**, specifically the first hydrogen S column of cc-pVDZ. The exact three exponents and positive coefficients are frozen from PySCF v2.15.0. The determinant remains in the full prescribed named basis; no primitive uncontracting, solver, optimization, or changed Hamiltonian.

The reusable shortcut is to express the normalized contracted orbital's density in nine positive primitive-pair components. The exact finite overlap Gram matrix admits a conservative positive spectral sandwich; that bounds the kinetic and nuclear traces, direct Coulomb term, and exchange self cancellation with the proper signs. All 81 ordered density-pair self terms, both electron–nuclear orientations and all open-chain pair multiplicities are included. This avoids dense integral tensors, numerical diagonalization, and fitting; the physical proof uses exact directed scalar arithmetic, O(9+81+N) work for each fixed cell. The same positive-contraction argument can potentially transfer to other positive contracted columns, but other basis families must separately establish their literal parsing, normalization and source scope.

| N | R (bohr) | Certified upper Ha/atom (display approximation) | Active lower Ha/atom (display) |
|---:|---:|---:|---:|
| 10 | 2.8 | −0.394843918544 | −0.676886 |
| 10 | 3.2 | −0.406886320625 | −0.645979 |
| 10 | 3.6 | −0.408275297601 | −0.618845 |
| 30 | 2.8 | −0.391937106169 | −0.679530 |
| 30 | 3.2 | −0.406585655064 | −0.944549 |
| 30 | 3.6 | −0.408251503323 | −0.621694 |
| 50 | 2.8 | −0.390574383733 | −0.992107 |
| 50 | 3.2 | −0.406444705742 | −0.944433 |
| 50 | 3.6 | −0.408240348813 | −0.622270 |

Exact storage totals are the **same outward 12-decimal per-atom tick multiplied by N**, as in [UPPERS.csv](UPPERS.csv). All exact active lower sanity and negative material gates passed, nine of nine (threshold six). The displayed physical ground-energy intervals remain wide (0.21–0.60 Ha/atom); numerical precision of our upper arithmetic is not a claim that the trial energy is exact.

Both independent actual generic proofs passed: A all36 control names and three unrelated maximal shape durable synthetic proofs, B all38 and three independently checked durable proofs. A and B independent target reviewers checked all nine raw literal inputs and directed interval terms. A reviewer used independent 100-digit exact-rational outward reference (2,574 raw fields); B reviewer used a separate 100-digit directed Decimal reference (all primitive, density, pair, Gram and total enclosures). Both actual child and external parent exited0, frozen before crosscomparison. A independent generic reviewer d8f3b1c155aef8d1cf8c640562f2c4dc75c4b0e5e46c95373066b5e916878762, A target review 4df703895ef50e43ae7663d03f848b392ef2d879cca065f025210af99539fd1c; B generic reviewer c60d5d88fb40bf993cfe3a7734ce0edc895cab78591d77d84769993ffb82bc03; B target review dedebb4d0ee8f576501675e49d450aab9c57d5ad7e4cfd7fc8112d6c0a266bb4. Both original separate target clocks and shared aggregate limits passed, one CPU/lane. B target external actual elapsed1.60 seconds; A external actual elapsed ~0.97 seconds, excluding setup/independent reviews.

[Crosscomparison](CROSSCOMPARE.json) [source](crosscompare.py) proves all nine common row fields and upward ticks equal. The 11 common exact interval comparisons per row (including total/per-atom U and Gram projector bounds) overlap; the selected conservative maximum valid upper is identical to each implementation. Both final manifests and proof source retained. A independent reference was actually run as inline read-only Python; the methods/counts and exact raw hashes are preserved in independent A notes, but the standalone audit script/stdout was not separately archived. B independent target/generic audit scripts and stdout are archived exactly; no missing audit was reconstructed. Both formal native checkers and full raw proof records are archived in either case.

Official data source main05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, exact twin source SHA/Git/metadata, exact PySCF basis Git34e31ef01a8f2f5906abd07ef8b7a83cfbaa5282 and normalization source 32990670de9edf0bb00e13abc14782d40d19c141. Claim233b2250fff3cc8067517a737e6b93650cad5077; current registry prior had all nine IDs absent. No lower changed.

Full reproducible paired proof archive ten ordered parts under [archive/](archive/); concatenate in order and decompress/untar. Compressed SHA-256 `d480ad11553c2264450d8c396f565b4b7d4af28379426ac5a6d04f873082e746`, tar SHA-256 `61e62c24fae6d72d63b37f24f4c4404e7dd8d37ba6930ec1b861eb16e500a323`. All 219 files include actual literal input, checker source, raw proof/row output, actual native/outer clocks and cap observations, independent review and export/crosscomparison; four private path labels in review text replaced and original/shared hashes documented. No mathematical source proof bytes modified.

Coverage now **1,086/1,868 (58.1%)**, Hchain **42/248** explicit uppers; all 1,868 lower bounds unchanged. No official leaderboard submission.
