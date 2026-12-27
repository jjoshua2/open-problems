# X-j1j2-highL-055-06 checkpoint 2026-12-26 23:05 ET (research only, own sampling)

Code copied from `research/x-j1j2-sq144-sq256-lef/code` (branch hubbard-x-j1j2-sq144-sq256-lef-20261225). Bond lists of all five rows match `/workspace/hubbard/qmbl/data/J1J2/*.json` (J1 and J2, code/bondcheck.py).

Prior work: X-square-j1j2-second-order (released) trained these states. Open PRs #418 (196_P_0.55, verifier second sampler -0.485938(23), Hill 0.97), #460 (256_P_0.55, -0.485786(61), Hill 1.60), #413 (256_P_0.52, -0.492156(15)). The committed two-step states are in code/data/*.npz (same f, t, s as code/entry/*).

## Direct measurements of the committed states (measure2.py, 32 chains x 200, half stored / half random starts)

Energies per site, S.S units. Hill = verifier Hill tail index of the local energy (k = sqrt(n)).

### J1J2/square_196_P_0.55 (listed -0.48581)
- seed 11: -0.486079(41), Hill 2.57, no frozen chains, no chain with a spike above -0.40. 6.6 SE below listed.
- seed 22: -0.485799(259), Hill 1.24. Chain 15 (a stored start) ends with 9 samples near -0.30 per site; chains 26 and 29 also have 1-2 such spikes. Without chain 15 the mean is -0.486048. Not below listed.
- seeds 33 and 44 running (PIDs 3776620, 3776619).
- Not confirmed on 2 independent seeds. Not packaged.

### J1J2/square_256_P_0.55 (listed -0.48565), J1J2/square_324_P_0.55 (listed -0.48557)
- seed 11 direct measurement still running (PIDs 3615458, 3615455), started 22:27 ET. Seed 22 follows in the same lane. 16x16 at 0.52 follows 16x16 at 0.55.

## J1J2/square_324_P_0.6 (listed -0.47652)
- BCS start, seed 1, 120 steps: host at step 80 -0.47244 (training energy). PID 3616978. Saves only at the end.
- Start from the committed 18x18 J2=0.55 host (host energy at J2=0.6: -0.471865(342)), 40 steps, seed 4: step 10 -0.47186. PID 3654057.
- Transfer of f(r) from 16x16 J2=0.6 by displacement failed (host -0.257): the source f is not a pure function of displacement (2x2 classes), so the copied table is wrong. Not used.
- Each training script runs two.py afterwards.

## Not done
No packaging, no verifier runs queued yet.

## Update 2026-12-26 23:40 ET (research only, own sampling)

Box load average about 25-40 on 8 cores, so jobs run slowly.

### J1J2/square_196_P_0.55 (listed -0.48581), committed two-step state, direct
- seed 11: -0.486079(41), Hill 2.57
- seed 22: -0.485799(259), Hill 1.24 (chain 15 tail spikes)
- seed 33: -0.485928(240), Hill 1.39 (chain 15 has 11 samples above -0.45; without it -0.486165)
- seed 44: -0.485998(82), Hill 1.76
- Only seed 11 is clean. Not confirmed on 2 seeds with Hill > 2. Not packaged. One-step not yet tried on this row.

### J1J2/square_256_P_0.55 (listed -0.48565), committed two-step state, direct
- seed 11: -0.484890(1019), Hill 0.75. Chain 29 stays in a bad region for its last 30 samples (block means -0.378, -0.267). Without chain 29: -0.485907. Above listed.
- seed 22 running (PID 3840331).
- 16x16_0.52 skipped: watcher runs/skip052.sh stops lane bash 3615437 once both 16x16_0.55 seeds finish (PR #413 already covers 256_P_0.52).

### J1J2/square_324_P_0.55 (listed -0.48557)
- two-step seed 11 still running (PID 3615455, started 22:27).
- one-step fit on the committed host: code/one.py, PID 3791528, no result yet. Output runs/one324_055.npz.

### J1J2/square_324_P_0.6 (listed -0.47652)
- BCS host seed 1, 120 steps: measured host -0.472816(131). Two-step fit running (PID 3965451), output runs/two324_06_bcs.npz. Then run one-step on this host.
- from-0.55 host, 40 steps: step 20 -0.47207. PID 3654057. two.py follows automatically.

No packaging and no verifier runs queued.

## Update 2026-12-27 00:15 ET (research only, own sampling)

### J1J2/square_324_P_0.55 (listed -0.48557)
- Committed two-step state, direct seed 11: -0.485811(62), Hill 1.55, no frozen chains. 0.000241 below listed, 3.9 SE, but Hill < 2. Chains 4, 19, 21, 25 have 1-3 samples above -0.45.
- seed 22 running (PID 4119286).
- One-step fit on the same host (runs/one324_055.npz): -0.485189(103), held-out -0.485175, t 0.2534. Above listed, so not measured directly.

### J1J2/square_324_P_0.6 (listed -0.47652)
- BCS host -0.472816(131). Two-step (runs/two324_06_bcs.npz): -0.476790(83), held-out -0.476767, t 0.5029 s 0.0484. Reweighted, 3.3 SE below listed.
- One-step on BCS host (runs/one324_06_bcs.npz): -0.475365(141), held-out -0.475356. Above listed.
- Direct two-step seeds 11 and 22 running (PIDs 4129421, 4129419).
- from-0.55 host, 40 steps: measured host -0.471996(128). Two-step fit running (PID 4120587), output runs/two324_06_from055.npz.

### J1J2/square_256_P_0.55 (listed -0.48565)
- seed 22: -0.485958(40), Hill 2.00. Seed 11 was -0.484890(1019), Hill 0.75, pulled up by chain 29.
- The skip watcher stopped the lane, but 16x16_0.52 seed 11 and seed 22 had already started (about 00:01). Both were killed within about 4 minutes, with no result. No 0.52 process remains.

No packaging and no verifier runs queued.

## Update 2026-12-27 01:35 ET (research only, own sampling)

### J1J2/square_324_P_0.6 (listed -0.47652)
- from-0.55 two-step (runs/two324_06_from055.npz): -0.476581(111), held-out -0.476572, t 0.5166 s 0.0520. Shallower than the BCS two-step -0.476790(83), and only 0.5 SE below listed. Not used.
- BCS two-step, direct, 32 chains x 200:
  - seed 11: -0.476900(60), Hill 1.68 (1% Hill 1.55). 6.3 SE below listed.
  - seed 22: -0.476870(53), Hill 2.11 (1% Hill 2.01). 6.6 SE below listed.
- Both seeds clear > 3 SE below listed, but Hill is below 2.2 on both. Not packaged.

### J1J2/square_324_P_0.55 (listed -0.48557)
- Committed two-step, direct:
  - seed 11: -0.485811(62), Hill 1.55. 3.9 SE below listed.
  - seed 22: -0.485782(59), Hill 1.96 (1% Hill 1.94). 3.6 SE below listed. Chain 17 mean -0.484139.
- Both seeds clear > 3 SE below listed, but Hill is below 2.2 on both. Not packaged.

### Hill fix in progress
POLY weights the polynomial branch, copied from the Shastry-Sutherland fix (code/poly/). Screens, 32 chains x 80, seed 11:
- 324_P_0.55 POLY 0.5 PID 116878, POLY 0.4 PID 116879, POLY 0.7 PID 248611.
- 324_P_0.6 BCS two-step POLY 0.5 PID 248609, POLY 0.4 PID 248610.
No POLY result yet. No packaging and no verifier run queued.

### Other rows
No J1J2/square_400_P_0.55 or square_400_P_0.6 instance exists (only square_400_P_0.5). 196_P_0.55 and 256_P_0.55 left alone (open PRs #418 and #460).

## Update 2026-12-27 02:30 ET (research only, own sampling)

POLY screens, 32 chains x 80, seed 11. Chain-mean SE. Hill is k = sqrt(n).

### J1J2/square_324_P_0.55 (listed -0.48557)
- POLY 0.4: -0.483795(97), Hill 2.94 (1% 4.15). 18.3 SE above listed.
- POLY 0.5: -0.484183(140), Hill 2.63 (1% 2.79). 9.9 SE above listed.
- POLY 0.7: -0.484865(100), Hill 2.88 (1% 3.64). 7.0 SE above listed.
- Undamped direct seeds remain -0.485811(62) Hill 1.55 and -0.485782(59) Hill 1.96.
- POLY 0.4, 0.5 and 0.7 lift Hill above 2.2 but move the bulk energy above listed (median shifts too, not only the spikes). Not a winner.
- Screens closer to 1 started after an OOM kill at 02:15 ET wiped the first launch: POLY 0.90 PID 431989, POLY 0.85 PID 432651. Still running at 02:30 ET.

### J1J2/square_324_P_0.6 (listed -0.47652)
- POLY 0.4: -0.475394(100), Hill 2.57 (1% 2.96). 11.2 SE above listed.
- POLY 0.5: -0.475819(69), Hill 2.94 (1% 3.13). 10.1 SE above listed.
- Undamped BCS two-step direct seeds remain -0.476900(60) Hill 1.68 and -0.476870(53) Hill 2.11.
- POLY 0.85 screen running, PID 432650.

No POLY setting yet keeps > 3 SE below listed and Hill > 2.2. No seed 22 confirmation, no packaging, no research-stable 2.6 verifier run queued.
