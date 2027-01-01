# ENT16 J2=1/8 weighted tangent lower bound: independent PASS (five periodic cells)

The original J2/J1=1/8 fixed-witness transfer of the FMP block-local/weighted tangent correction is independently reproduced. The stronger lower bound is **−0.5283699 J1 per site**, an exact decimal-rational increase of 0.0000224 (22.4 micro-J1/site) over the prior registered −0.5283923. No new variational state or ground-state phase identification.

| Comparison | Result |
|---|---:|
| Historical original corrected raw | −0.5283922952403828 |
| Old frozen-witness replay raw | −0.5283922952403828 |
| New weighted FMP raw | −0.5283698619851185 |
| New downward floor | −5283699/10000000 |
| Increase versus old raw | 22.3952403827733 micro-J1/site |
| Increase versus previous outward bound | 22.4 micro-J1/site |
| Independent source geometry | Five literal periodic cells, all PASS |
| Independent numerical replay | 112.005 s, one CPU; inclusive 332.2 s |
| Peak RSS / scratch | 854956 KiB / 992146 B |

| Exact finite QMBL instance | Old storage total | New storage total |
|---|---:|---:|
| J1J2/triangular_100_P_0.125 | -5283923/25000 | -5283699/25000 |
| J1J2/triangular_108_P_0.125 | -142665921/625000 | -142659873/625000 |
| J1J2/triangular_144_P_0.125 | -47555307/156250 | -47553291/156250 |
| J1J2/triangular_196_P_0.125 | -258912227/625000 | -258901251/625000 |
| J1J2/triangular_400_P_0.125 | -5283923/6250 | -5283699/6250 |

All totals are exactly 4N times the spin-convention physical lower. Independent geometry computed the 31 distinct entropy sites, D6 ordered overlap, weighted bond orbit and all 6N bonds for each period, including tilted 108. Official main/pin bytes independently fetched and compared to all five original exact Git blobs. The 64-site cell, open cells, other couplings and thermodynamic-limit claims are outside this scope.

## What changed and what was verified

Use the original [weighted tangent design](../ENT16-J125-FMP-weighted-tangent-design/DESIGN.md), credited ENT16-CORRECTED author and [LeftToSolve FMP proposal #426246](https://github.com/lefttosolve2/open-math-agents/pull/426246) as relevant prior arithmetic. Frozen original source c16_J2_0.125.npz (SHA256 3ec91c1e5a9e1df5aa7417a215c6137a7756cd3e2526047205c688a53b47ba17), T=51462/2^20, J2=1/8. Original author one cold-shield witness, PROPOSAL.npz, 77,614,050 bytes, SHA256 2fc15265948e3adc15b657801b607c8e8eb3b6a0bcdff78c65ad1764ef45dc84; exact input unchanged. The independent replay did not generate or optimize a new witness. 25 positive block-specific Loewner shifts, all61 factor and eight sector receipts; independent OLD, NEW and BLOCKS JSON bytes identical to original author's frozen ones, and fresh exact scalar/geometry audit. Both fixed material gates passed. This is same-kernel independent numerical and exact finite geometry verification under original IEEE binary64 error allowances, not arbitrary-precision or Lean certification.

The two earlier independent attempts stopped before target arithmetic (one cutoff, one source-namespace collision). The separately reviewed [v3 engineering change](../proof-namespace-manifest-validator/) and [prospective namespace-corrected design](../ENT16-J125-FMP-namespace-corrected-design/DESIGN.md) repaired only endpoint source custody and execution envelope, not proof math or witness. Actual source validation verified 56 original author files, closed 55 static copies (no duplicate large witness), 118 fresh PRELOCK entries, 19 independent runtime-owned paths, eight typed terminal modes, freshly repeated 64 generic namespace and 28 integration controls. The actual guard passed after new runtime files existed, before proof module import. Original author result and earlier two genuine pretarget failures remain archived.

Sole corrected independent run exit0, started 07:23:51.699 UTC and finished 07:25:43.704, strictly within the 600s inclusive / 300s numeric / one CPU / 2GiB AS/RSS cap. Validated complete 132 own terminal entries; no retiming, fallback, rerun, or source/threshold modification. This is a QMBL research result; no LTS-compliant submission or new official score is claimed, in particular the 77.6 MB witness exceeds LTS submission file constraints.

## Complete proof evidence and reproduction

[Portable proof archive](public-proof.tar.zst), 324,656 bytes SHA256 6e7b183cadf9dc6eb3381063efcc3b1c5d342209429d9230a76ac759c3382965. Native exact archive SHA256 09d60eabda247906366acb7c6ea0e8cef063354b55f232a5839fe2d96ad73ef8, restored with all original bytes. Public manifest SHA256 8691defcb59201974efb93be15577ba8a475c3854fd7209a75b377dfba416f3f; [redaction/exclusion map](REDACTION-MAP.json) (no substitutions needed, raw borrowed witness not included). Original author FINAL 7f1d28ac2d85a247fac6824a9ca4aec2704e4f7d04b96f0af6c55e900f4d27af; independent actual PRELOCK f8cb1b814c11ba5d3cbb4be16016f332e24ec22c50c8d4fbc532f368e3ec8fe8 and terminal 74485ee3f54a52fa3bc6b69538d96ae25093f612e84664c495f9f19737b228f9. Raw exact [RESULT](NUMERICAL-RESULT.json) SHA4ac922a2ea9109a18732d763c1edb0b5db23030abf71f382c0226a10635ded2e, [terminal arithmetic audit](TERMINAL-ARITHMETIC-AUDIT.json) SHA381e50e16ede517bc4fa6eea5813ec949d4f318933517d8a763574563a5f3c17. The raw supplied witness is retained separately with its exact hash; reproduce using authorized original bytes and fresh reviewed manifest/authorization, never alter the historical timer or bypass guard. Extract into a fresh directory and follow [portable README](PUBLIC-README.md); verify PUBLIC.sha256, PRELOCK.sha256 and TERMINAL.sha256.
