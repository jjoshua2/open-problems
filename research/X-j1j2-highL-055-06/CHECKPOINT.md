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
