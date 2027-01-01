# Generic FCC nearest-image exact tie controls — independent PASS

This is an exact integer geometry test of a proposed stable-index fix, not a correction to a live scorer, an independent energy measurement, or evidence of a historical score error.

The conventional cube is normalized to side 1. After centering, choose the two **largest absolute** coordinates for a signed half-cube translation only if their sum exceeds 1/2. Exclude **one** lexicographically first minimum index, rather than every tied minimum. Four conventional FCC cosets are 000, 011, 101 and 110 in half-side coordinates; each shift reduces a coordinate's squared norm by |c_i|−1/4. Thus the valid two-axis choice gives the minimum exactly. At a true nearest-image tie, the triangle inequality gives distance at least half the shortest lattice vector, hence squared radius ≥1/8.

Fixed generic signed c_i=k_i/20 with each k_i∈[-10,10]. Three distinct exact methods (native C++ 13 centered images, Python four independent conventional cosets, separate V8 uncentered parity-lattice enumeration) have identical results:

| Check | Count |
|---|---:|
| Signed points | 9,261 |
| Signed axis permutations | 444,528 |
| FCC translations | 74,088 |
| Nonunique nearest | 1,242 |
| Strictly within cutoff | 6,615 |
| Corrected candidate failures | 0 |
| Legacy wrong distances | 520 |
| Legacy spuriously within cutoff | 240 |
| Legacy lattice-invalid translations (independent) | 600 |
| Sum of squared integer distances | 344,310 |

Both fixed mutations detected: c=(8,4,4)/20, legacy squared36/400 vs true56/400; all-equal (6,6,6)/20, legacy108/400 vs true68/400. Of 520 incorrect distances, 240 are too low and 280 too high. No nonunique true nearest image is strictly inside cutoff. The grid is intentionally rich in exact ties and must **not** be read as a physical frequency estimate.

Original [PRELOCK](PRELOCK.sha256) and [FINAL](FINAL.sha256) cover all three sources and actual native/runtime receipts. Native compile0.481s, C++0.032s, Python2.692s, total3.2047s; all native exits 0, stdout counts exact, empty stderr. Child HWM37,248KiB, one CPU at a time, 128MiB AS, 2MiB output caps. Separate independent replay and review [report](INDEPENDENT_AUDIT.md).

## Reproduce

In an empty writable copy of this directory, use g++ and Python3 with assertions enabled (CPU affinity 2 present in the original environment). Run:

```sh
sha256sum -c PRELOCK.sha256
sha256sum -c FINAL.sha256
python -I -B run.py
```

Replay times/HWM may vary. The integer counts and checksum must match the archived actual.jsonl. No submitted state or private archive is required.

Candidate and legacy exact integer semantics are intentionally isolated from actual JAX/C++ kernels. A subsequent prospective generic fixture must verify floating-point ties/rounding, derivatives and value-only proposal/update paths jointly, with explicit legacy-vs-corrected source and kernel compatibility. No production verifier/state code was changed. No claim of historical sampled failures or energy improvements. [Source-family review](../../log/2027-01-01-X-fcc-nearest-image-tie-review-Dot.md).

The independent V8 replay uses the same exact archived program: `node replay-v8.mjs` (portable I/O wrapper, not part of the original run). Verify `independent-v8-exact.js` SHA256 f90fc17d268d5c832c9ac80187c73082f7da4c7cd510efb82894ca5bd987ce4a.
