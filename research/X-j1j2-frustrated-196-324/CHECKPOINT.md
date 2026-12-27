# X-j1j2-frustrated-196-324 checkpoint 2026-12-27 03:10 ET (research only, own sampling)

Energies per site, S.S units. Code copied from `research/X-j1j2-highL-055-06/code` (branch hubbard-x-j1j2-highL-055-06-20261226), including poly/.
Claim: `claims/X-j1j2-frustrated-196-324.md` on research-index, commit c615524a.

## Rows excluded
- Open upstream PRs: 196_P_0.4 (#417), 196_P_0.45 (#416), 196_P_0.55 (#418), 256_P_0.45 (#461), 256_P_0.52 (#413), 256_P_0.55 (#460).
- Open claim X-j1j2-highL-055-06: 196_P_0.55, 256_P_0.55, 256_P_0.52, 324_P_0.55, 324_P_0.6.
- Open claim X-j1j2-sq144-sq256-lef: 196_P_0.6, 256_P_0.6, 256_P_0.5 (256_P_0.5 two-step 0.000451 above listed). That branch also measured 196_P_0.44: two-step -0.512036(44) vs listed -0.512, a tie.

## Two Lanczos steps on the same-size host from the nearest trained J2 (reweighted estimate, two.py, 40 samples x 64 chains)
Hosts are the committed trained f of the neighbouring J2 on the same lattice (data/*.npz), used unchanged; t and s are refitted for the target J2.

| row | listed | host | two steps | held-out | vs listed |
|---|---|---|---|---|---|
| square_256_P_0.44 | -0.51188 | -0.510093(74), f from 0.45 | -0.511827(40) | -0.511774 | 0.000053 below, ~1.3 SE: tie |
| square_256_P_0.48 | -0.50147 | -0.499340(67), f from 0.52 | -0.501536(70) | -0.501434 | 0.000066 below, ~0.9 SE: tie |
| square_196_P_0.46 | -0.50675 | -0.504879(64), f from 0.45 | -0.506680(41) | -0.506653 | 0.000070 below, ~1.7 SE: tie |
| square_324_P_0.44 | -0.51179 | -0.510119(54), f from 0.45 | -0.511772(32) | -0.511753 | 0.000018 below, ~0.6 SE: tie |

No row clears 3 SE below listed, so no direct seeds, no packaging, no verifier run.

## Still running at checkpoint
- two.py square_324_P_0.46 (host f from 18x18_0.45), PID 530411, lane bash 510731. Then the lane ends.
- two.py square_324_P_0.48 (host f from 18x18_0.45), PID 543370, lane bash 519604; then 196_P_0.48 (host f from 14x14_0.45).

## Notes
- fit.py with sym=1 projects the start onto symmetric 2x2 classes. The 16x16 trained f is not preserved by that projection (max change 1.6; projected host energy -0.405), so the 16x16 continuation fit started from a damaged state and was stopped. 18x18 and 14x14 hosts are preserved. The 18x18_0.44 continuation reached step 10 at -0.51007 after 880 s and was stopped as too slow; two.py uses the host f directly, so it is unaffected.
- xfer2.py same-size copy changed the 16x16 f (sign averaging); same-size hosts here are exact copies of the source f.
- Not measured yet: 196_P_0.48, 196_P_0.5, 256_P_0.46, 324_P_0.46, 324_P_0.48, 324_P_0.5, and the released-claim rows 324_P_0.4 and 324_P_0.45 (earlier own sampling -0.52290(6) vs listed -0.52259, and -0.50906(3) vs listed -0.50874, with Hill 0.97 to 1.9 reported for that family).
