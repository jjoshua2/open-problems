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

## Update 2026-12-27 04:00 ET (research only, own sampling)

No open upstream PR for J1J2/square_324_P_0.4 or square_324_P_0.45 (checked all 489 open PRs). The earlier claim X-square-j1j2-second-order is released. Both rows are in the open claim X-j1j2-frustrated-196-324.

POLY screens, 32 chains x 80, chain-mean SE. Hill is k = sqrt(n). POLY is baked into the packaged state by scaling t and s by POLY; on these samples the exponential switch a is at most 1e-9, so this matches the POLY environment damping.

### J1J2/square_324_P_0.45 (listed -0.50874), committed two-step state code/data/18x18_0.45.npz
- POLY 0.80 seed 11: -0.509066(36), Hill 1.91 (1% 2.06). 9.1 SE below listed, but Hill < 2.2.
- POLY 0.70 seed 11: -0.508876(39), Hill 2.80 (1% 4.41). 3.5 SE below listed.
- POLY 0.70 seed 22: -0.508951(32), Hill 3.16 (1% 3.90). 6.6 SE below listed.
- Both seeds clear > 3 SE below listed and Hill > 2.2. Pooled -0.508921(25), 7.3 SE below listed.
- Packaged entry_poly045_p70 (t 0.30708484432782135, s 0.027693424358994474). Stored 16 configs: JAX vs C++ max |d logpsi| 3.0e-11. Fresh single-configuration evaluations of the worst chain points agree to < 3e-9. Sequential one-at-a-time chain updates drift to 1.7e-7, the same pattern as the committed undamped 18x18_0.45 entry (1.6e-7). Check peak RSS 454 MB. make_entry.py itself peaked at 854 MB and was stopped before it printed.
- research-stable 2.6 score queued on /tmp/op_verify.lock, flock PID 634110, waiting behind the honeycomb-7x7_98_P_0.2 score. Output entry_poly045_p70/rs26/score_cpp_seed1_hc256_s8192.json.

### J1J2/square_324_P_0.4 (listed -0.52259), committed two-step state code/data/18x18_0.40.npz
- POLY 0.80 seed 11: -0.522781(87), Hill 2.23 (1% 1.66). 2.2 SE below listed. Not > 3 SE.
- POLY 0.70 seed 11: -0.522827(65), Hill 2.58 (1% 2.46). 3.6 SE below listed, Hill > 2.2.
- POLY 0.70 seed 22 still running, PID 625593, output runs/poly04_p70_s22.log. Not confirmed, so not queued for the verifier.
- Candidate package entry_poly04_p70 (t 0.34880003235424484, s 0.03328638555976852). Stored configs JAX vs C++ 2.5e-11; sequential chain largest difference 3.3e-9. Peak RSS 445 MB.

### Finished two-step fits (reweighted)
- square_324_P_0.46: two steps -0.506436(27), held-out -0.506430, vs listed -0.50651. 0.000074 above listed. Not a win.
- square_324_P_0.48: two steps -0.501430(34), held-out -0.501418, vs listed -0.50139. 0.000040 below listed, 1.2 SE. Tie.
- square_196_P_0.48 was not started. The lane supervisor PID 519604 was paused so the POLY screens could use the second slot, then continued at this checkpoint.
