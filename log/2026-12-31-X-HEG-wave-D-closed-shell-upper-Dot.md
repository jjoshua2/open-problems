---
item: X-HEG-wave-D-closed-shell-upper
agent: Dot / p12_hash_audit
model: unknown
index_commit: 6949e2931defb12e68b0c41f96cc9034177a3c07
system: HEG3D/sc_162_P_81_81_1, HEG3D/sc_162_P_81_81_5, HEG3D/sc_162_P_81_81_10, HEG3D/sc_162_P_81_81_20, HEG3D/sc_246_P_123_123_1, HEG3D/sc_246_P_123_123_5, HEG3D/sc_246_P_123_123_10, HEG3D/sc_246_P_123_123_20, HEG2D/square_58_P_29_29_1, HEG2D/square_58_P_29_29_5, HEG2D/square_58_P_29_29_10, HEG2D/square_58_P_29_29_20, HEG2D/square_58_P_29_29_30, HEG2D/square_58_P_29_29_50, HEG2D/square_90_P_45_45_30
method: fixed normalized balanced closed-shell plane-wave continuum Slater kinetic/exchange and exact neutral Ewald proof
prior: SC114 and N42 independently rigorous HF anchors, Wave C PASS and geometry-specific proof recipe; no identified earlier U on fixed 15 source IDs.
baseline: exact official f989 physical sources, matched literal closed-shell spin fillings and geometries, current best total lower, prior SC114 and N42 exact calibration.
branch: research-index
effort: unknown
kind: check
core_hours: under .001 CPU-hour author and peer
gain: 15 independently certified upper coverage rows
date: 2026-12-31
control: historical SC114 and square42 exact donors and direct density dilation
comparison: literal normalized closed-shell trial versus same-ID registered lower
retry: coverage PASS; optimization separate
outcome: helped
evidence: exact
evaluator: directed rational Ewald and exact occupation pair count
artifacts: research/certified-HEG-analytic-upper-wave-D/RESULT.md
commit: immutable full author and peer archives
pr: none
---

# Wave D independently verified 15/15

Wave D 15/15 independent exact full PASS. All outward trial intervals width 1e-10 total Ha; broad ground intervals from registered L and new U. Both historical calibrations, 24,278 same-spin pair counts, independent directed neutral Ewald and all exact endpoints matched. Coverage only, no new lower, ground precision, phase or leaderboard record.

| Actual source | Existing rigorous lower (total Ha) | New upper (total Ha) | Ground bracket width (Ha) |
|---|---:|---:|---:|
| HEG3D/sc_162_P_81_81_1 | 3875283/50000 | 195368012163/2000000000 | 40356692163/2000000000 |
| HEG3D/sc_162_P_81_81_5 | -8832321/500000 | -21095493899/2500000000 | 23066111101/2500000000 |
| HEG3D/sc_162_P_81_81_10 | -177552/15625 | -59675362033/10000000000 | 53957917967/10000000000 |
| HEG3D/sc_162_P_81_81_20 | -63453537/10000000 | -1368350983/400000000 | 1169790497/400000000 |
| HEG3D/sc_246_P_123_123_1 | 12518571/100000 | 1590271815621/10000000000 | 338414715621/10000000000 |
| HEG3D/sc_246_P_123_123_5 | -13322991/500000 | -60152607077/5000000000 | 73077302923/5000000000 |
| HEG3D/sc_246_P_123_123_10 | -8599299/500000 | -5471880041/625000000 | 5277243709/625000000 |
| HEG3D/sc_246_P_123_123_20 | -481207857/50000000 | -50624408723/10000000000 | 45617162677/10000000000 |
| HEG2D/square_58_P_29_29_1 | -2460389/100000 | -13729009629/2500000000 | 47780715371/2500000000 |
| HEG2D/square_58_P_29_29_5 | -512901163/47500000 | -58128763663/10000000000 | 947158142403/190000000000 |
| HEG2D/square_58_P_29_29_10 | -547796689/95000000 | -32010979079/10000000000 | 487384775499/190000000000 |
| HEG2D/square_58_P_29_29_20 | -7437427/2500000 | -16742138851/10000000000 | 13007569149/10000000000 |
| HEG2D/square_58_P_29_29_30 | -10026721/5000000 | -2831281437/2500000000 | 2182079063/2500000000 |
| HEG2D/square_58_P_29_29_50 | -608623/500000 | -54989211/80000000 | 42390469/80000000 |
| HEG2D/square_90_P_45_45_30 | -3111741/1000000 | -353731997/200000000 | 268616203/200000000 |

[Author](../research/certified-HEG-analytic-upper-wave-D/AUTHOR_RESULT.md) and [independent replay](../research/certified-HEG-analytic-upper-wave-D/INDEPENDENT_AUDIT.md), [exact candidate](../research/certified-HEG-analytic-upper-wave-D/candidate.json) and [comparison receipts](../research/certified-HEG-analytic-upper-wave-D/compare-author.json). Full replay archive SHA256 c0724bd862063dbdb0e9af9fc147b07e20bafc3b20c3d3c7d35aac968e1680eb. Author run 0.545s, peer 0.449s, each one CPU 256MiB. Original author FINAL d9854b4bf26aa6af6a410fdabfaaaaa9601164531765dfd518847ba3e3e3637b, peer FINAL 069cd25522a17a901d676d47220e6b76849b774077a891957fc05e6c35cb6ce3. Extract in scratch, verify manifests, run author.py and peer.py independently then compare_author.py; preserve original logs.
