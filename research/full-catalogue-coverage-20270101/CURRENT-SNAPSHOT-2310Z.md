# Full catalogue explicit upper/lower coverage, January 1 2027 23:10 UTC

Read-only canonical-ID reconciliation on the same pinned official manifest [catalogue.csv](catalogue.csv): 1,868 literal official IDs (not a current open-contest count), Git blob 12a1b1b8f720e32d3635b8da7cc87bdabd5b2c8c. Current exact registries, verified against GitHub:
- [Lower CSV](https://github.com/jjoshua2/open-problems/blob/1a8fb77aea6ee8593a098077d9cf0e29908ef798/BEST_CERTIFIED_LOWER_BOUNDS.csv), blob e62e795968c0c28c730a4c78d1324512d4bb8c86: 1,868 distinct active lower entries, 6,399 historical ledger rows.
- [Explicit finite upper ledger](https://github.com/jjoshua2/open-problems/blob/211db817f038dc03d2abd31389ed10dd028c7c16/CERTIFIED_FINITE_VARIATIONAL_UPPERS.md), blob b8450f4183ca2fb8f049ba7820bdd02b7a573c96: 830 distinct canonical IDs, all on the pinned catalogue and with active lower.

| Family | Official | Active lower | Explicit upper |
|---|---:|---:|---:|
| Atom | 114 | 114 | 53 |
| BoseHubbard | 8 | 8 | 8 |
| HEG2D | 73 | 73 | 31 |
| HEG3D | 249 | 249 | 58 |
| Hchain | 248 | 248 | 33 |
| Heisenberg | 143 | 143 | 63 |
| Holstein | 33 | 33 | 33 |
| Hsheet | 3 | 3 | 0 |
| Hubbard | 225 | 225 | 34 |
| HubbardHolstein | 43 | 43 | 35 |
| Impurity | 12 | 12 | 5 |
| J1J2 | 152 | 152 | 65 |
| Kitaev | 7 | 7 | 0 |
| Molecule | 348 | 348 | 256 |
| QDot2D | 82 | 82 | 80 |
| ShastrySutherland | 29 | 29 | 20 |
| Solid | 11 | 11 | 0 |
| TFIsing | 41 | 41 | 29 |
| tJ | 33 | 33 | 13 |
| tV | 14 | 14 | 14 |
| TOTAL | **1868** | **1868** | **830** |

**1,038 current canonical IDs lack a dedicated explicit upper ledger row.** This is 44.43% explicit upper coverage. Historical independent proof archives, accepted variational scores and other un-migrated results may exist. This is not a count of directly comparable matched models, narrow two-sided intervals, FP32/64 exact solutions, or official records; literal model/source scope and comparability still require audit.

Method (metadata only, no target physics): read CSV canonical IDs; read upper ledger first table column after stripping backticks and literal historical suffix; match exact IDs, exclude nonofficial prose/table entries; deduplicate; intersect ID sets with current active lower CSV. Count by family. Confirm no nonofficial upper IDs and that lower set equals official manifest. Current explicit upper additions include HEG2D Wave E18, Hchain18 and HubbardHolstein15, as well as independent spin transfers. Historical snapshot remains unchanged.

Metadata correction (2027-01-01 23:40 UTC): the earlier header retained the preceding 812-row blob/count; the family table and 830 total were already correct. Independently recounted the exact pinned CSV and exact current upper ledger bytes (Git blob hashes above): 1,868 official and active lower IDs, 830 matched distinct upper IDs, no mismatch between official and lower sets. No energy or proof endpoint changed.
