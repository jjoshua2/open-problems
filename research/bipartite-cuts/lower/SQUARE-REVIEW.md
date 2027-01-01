# Periodic square corollary

**Pass on all 14 supplemental squares.** The [even-length argument](LOWER-REVIEW.md) applies twice to ordinary periodic squares. In each direction hold the other side fixed. Both the source and destination sides must be even and at least four. Divisibility of the side lengths is unnecessary. A donor certificate in physical spin units per site transfers unchanged. Its raw Pauli total scales by the ratio of the numbers of sites.

The [independent script](square_supplement.py) uses the coordinator's extracts of QMBL metadata at `05ae8fd7ab5a4e4baf336d4f658590397ecec1fc`. The source blob identifiers are taken from those receipts. Checking a metadata extract cannot reproduce the Git blob identifier of the full upstream file. The script checks the model, instance, site count, boundary, empty parameters and normalization. It constructs periodic rows and columns separately and compares every unordered edge with the positive nearest-neighbor list returned by `square_cluster` at research pin `70050a3a46e3ebc29f66d124198810e6b360d11e`. The pin supplies only the geometry and units. No sampler is used.

The four finite-path endpoints at sides 24, 48, 72 and 96 were matched with the exact pre-rounding fractions and raw totals in the [manifest](../../certified-square-heisenberg-finite-path/finite_manifest.md). The script chooses the best smaller registered donor among those four and the side-four Marshall certificate. Side 72 ties side 48, so the shorter donor suffices at sides 80 and 88.

| Target sides | Donor side | New physical lower per site |
| --- | ---: | ---: |
| 6 | 4 | $-44913932833723/64000000000000$ |
| 26, 28, 30, 32, 36, 40, 44 | 24 | $-673614403/1000000000$ |
| 52, 56, 60, 64, 80, 88 | 48 | $-673599901/1000000000$ |

Reproduce the [exact comparison](square-replay.csv) with `python3 -B square_supplement.py INDEX PRECLAIM_LOWER_CSV METADATA_DIRECTORY`. Use the research-index checkout with the stated pin, the pre-transfer lower table and the directory of `square_N_P.json` metadata extracts. Python 3.12.16, exit zero, 0.80 CPU seconds.
