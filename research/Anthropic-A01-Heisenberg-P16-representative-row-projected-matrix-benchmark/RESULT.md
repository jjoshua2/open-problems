# A01 actual exact representative-row benchmark — PASS

Anthropic-inspired signed operator-frame idea, applied to the existing literal periodic 4×4 Heisenberg spin-half nearest-neighbor archive. The two arms share the same independently verified orbit maps; historical literal NN-only full-word baseline is reconstructed without diagonalization or energy. The representative-row identity multiplies one signed orbit row by its exact Gram multiplicity, preserving the complex character, rejected stabilizers, and all original bond multiplicities.

| Metric | Literal baseline | Representative row |
|---|---:|---:|
| Median full matrix build + serialization/hash | 6.456738135 s | 0.433868257 s |
| Edge applications per complete build | 12,070,976 | 155,328 |
| Exact complex cells | 732,916 | 732,916 |

**14.881794× assembly speedup, 77.71× fewer edge applications, all seven alternating pairs won.** The 37 complete matrices compared byte-for-byte in every round, with 10,040 genuine nonzero imaginary entries. Actual independent literal edge-first raw replay on a separate CPU matched all 732,916 complex (1,465,832 signed components) entries plus full exact representatives/Gram/rejected metadata, raw matrix SHA 2f237e5d0a792a1f5d1f61f6d2558c9e3249060a9b9ca9e148cd58ec68d1c1e8, native0. Both median figures include the matrix allocation/serialization/hash in each arm. Shared preprocessing 6.763908840 s and actual single durable writer 0.022479780 s; illustrative one-build total with the shared prep and writer gives about 1.84×, not separately timed. No eigensolver, energy, phase or leaderboard speed claim. Scope exactly these 37 symmetry blocks only.

Original paired benchmark wall 54.717s within90s, native0, 2756 monitored samples, maximum observed aggregate AS96.3MB/RSS64.0MB, zero residue. All23 exact generic controls passed prior to corpus. Independent raw replay took13.796s; independent review SHA132b5491d9452259d1e9bb56ae351e4f327ce972c53a1f4c2041099d19f276a3. The prior independent v1 metadata-only assertion omitted the final 190-byte monitor append; v2 corrected this and independently reconstructed all matrices without rerunning the benchmark. No new physics registry entry.

## Reproducibility

Six numbered parts concatenate to gzip SHA-256 00df82b1ece965372cde13c9723077ee62598e61280499a2e94b42fa2ffcf7eb, 329088 bytes. Verify parts.sha256 and `cat part-* > evidence.tar.gz`, extract into a new directory, then check files.sha256 (37 files). Contains literal official source, archived baseline, checker disabled/active, generic controls, exact MATRIX.bin and block metadata, all individual pair times, full original root native monitor/authority/caps, independent source/activation/raw review and independent literal replay source and actual output. The raw matrix is full signed int32 little endian, not sparse. Historical clock and source admission cannot be reused as fresh run authority.
