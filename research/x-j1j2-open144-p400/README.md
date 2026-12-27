# X-j1j2-open144-p400 (checkpoint 2026-12-26 22:20 ET)

Energies per site, S.S units. Own direct sampling unless marked reweighted. Listed values: J1J2/square_144_O_0.3 -0.5388425, J1J2/square_400_P_0.5 -0.4967987. Neither row has an entry on upstream/main.

## Hamiltonian check

Bond lists of the local code match the v1.14.3 verifier for both rows (open 12x12: 264 nearest-neighbour and 242 diagonal bonds; periodic 20x20: 800 and 800).

Host local energy of the open 12x12 pair state vs v1.14.3 connected elements: max difference 8.0e-13 (column 2 of the C++ probe; column 0 is log|psi|, not the energy). The same check on 20x20 was stopped because the JAX/NetKet build reached about 1.2 GB RSS, over the 0.8 GB limit. For 20x20 the C++ local energy agrees with an independent reconstruction from the C++ bond ratios to 1e-13, and the 20x20 bonds are the same periodic square bonds already checked on smaller cells.

## J1J2/square_144_O_0.3

Open-boundary sine-mode d-wave BCS pair function (d = 0.5, d_xy = 0.2), then stochastic reconfiguration with f tied by reflections in the two axes, inversion, and i <-> j (2664 parameters). A 90-degree rotation is not imposed.

- Untrained open BCS host: -0.534873(160).
- Trained host, 200 SR steps: -0.536312(141). Continuation of 60 steps did not improve it: -0.535920(127).

Two exact Lanczos steps, polynomial form:

| host | reweighted two steps | direct seed 11 | direct seed 22 | direct seed 33 |
|---|---|---|---|---|
| untrained BCS | -0.538757(174) | -0.538521(73), Hill 2.73 | -0.538653(125), Hill 2.33 | |
| trained | -0.538940(127), held-out -0.538926 | -0.538955(64), Hill 2.86 | -0.538910(55), Hill 2.79 | -0.538810(88), Hill 2.25 |

Untrained pool: -0.538555(63), 4.6 SE above the listed value.

Trained seed 11: one chain (index 25, a random start) stayed on one configuration for all 200 samples, local energy +1.42877 per site. That frozen chain is left out of the number above; the stored-start half of seed 11, which does not include it, is -0.538936(103).

Trained pool of seeds 11 (frozen chain removed), 22 and 33: -0.538907(37), 0.000065 below listed, 1.73 SE. Seeds 22 and 33 alone: -0.538882(46), 0.85 SE below listed. Not more than 3 SE below, so not packaged and no verifier score was queued. Longer direct seeds 44 and 55 (500 samples x 32 chains) were left running.

## J1J2/square_400_P_0.5

- Periodic d-wave BCS host: -0.490805(111).
- Two Lanczos steps on that host, reweighted: -0.495022(167), held-out -0.494640. About 0.0018 above listed -0.4967987.
- SR training from BCS, translation + D4 symmetric f (808 parameters): step 40 E/N -0.49228. Still running (120 steps). It saves only at the end; fit.py now writes a checkpoint every 10 steps if CKPT is set, for later runs.
- Transfer of the trained 16x16 J2 = 0.5 pair function to 20x20 by sublattice and displacement gave a bad host (about -0.25) and was not used. The 16x16 trained host is -0.49446 and its two-step state -0.496463, from the sibling run.

## Next step

Finish the 20x20 training, apply two Lanczos steps, and measure with two direct seeds. For the open 12x12 row, pool the longer seeds; the present gap is only about 0.00006 per site, so a >3 SE win needs either a smaller error or a better state (the frozen chain also needs a guard).

## Update 2026-12-26 22:39 ET

Longer direct seeds of the trained open two-step state (500 samples x 32 chains), no frozen chain:
- seed 44: -0.538834(41), Hill 2.58. Stored half -0.538833(70), random half -0.538835(47).
- seed 55: -0.538898(35), Hill 1.88. Stored half -0.538924(46), random half -0.538871(54).

Pool of seeds 44 and 55: -0.538871(27), 1.05 SE below listed -0.5388425.
Pool of seeds 11 (frozen chain 25 removed), 22, 33, 44 and 55: -0.538883(22), 0.000041 below listed, 1.86 SE. Not a >3 SE win. Seed 55 Hill 1.88 is below 2.2.

Open-boundary spin Jastrow on the trained pair host, classes: nearest-neighbour edge, diagonal edge, nearest-neighbour bulk, diagonal bulk.
A short scan looked low, but those runs were not equilibrated. Longer runs (burn 40, 30 samples):
- v = 0: -0.535456(352), last half -0.535852.
- diagonal Jastrow (0, 0.01, 0, 0.015): -0.536507(396), last half -0.537302.
- nearest-neighbour Jastrow (-0.01, 0, -0.01, 0): -0.537370(445).
- larger diagonal Jastrow (0, 0.04, 0, 0.06): drifted to about -0.515 to -0.521, worse than the host.
On 24 samples of the small diagonal Jastrow host, E_L/site mean -0.536311. No two-step measurement of a Jastrow state was finished: W at the neighbours of each neighbour is too slow in the Python path, and the host gain is small.

20x20 training still running: step 70 E/N -0.49234. No fit400.npz yet.

## Update 2026-12-27 02:16 ET (research only, own sampling)

### J1J2/square_400_P_0.5

Listed values in `qmbl/data/J1J2/square_400_P_0.5.json`, per site, S.S units: best row -0.49684 (ViT, arXiv:2602.02665, sigma 0.016 total); the CNN-MPS row used earlier is -0.4967987. No entry on upstream/main and no open upstream PR for this row.

The 20x20 SR training finished (runs/fit400.log, runs/fit400.npz): step 120 E/N -0.49257, measured host -0.492613(92). A fresh host measurement inside two.py gave -0.492635(56).

Two Lanczos steps on the trained host: started 01:37 ET, killed by a box-wide OOM at about 02:14 ET before saving (the fit writes only at the end). Restarted 02:15 ET. No two-step result on the trained host yet. The BCS-host two-step remains -0.495022(167) reweighted, held-out -0.494640, above both listed rows.

POLY screens (polynomial branch weight 0.3, 0.5, 1.0) on the BCS-host two-step state, seed 11, 32 chains x 40: started, no result yet; the first launch was also killed by the same OOM and was restarted.

### J1J2/square_144_O_0.3 (listed -0.5388425)

POLY = 0.5 on the trained open two-step state, seed 11, 32 chains x 60 (runs/poly/openO_p0.5_s11):
- Chain 25 (random start) is frozen on one configuration, local energy +1.41746 per site, the same frozen chain seen in the undamped seed 11.
- Without chain 25: -0.538214(97), Hill (sqrt n) 3.04, Hill (1%) 3.05. This is 0.000628 above listed, 6.5 SE above. Stored half -0.538112(147), random half without chain 25 -0.538322(124).
- POLY 0.5 raises the Hill index but loses about 0.0007 per site against the undamped pool -0.538883(22). Not a win.

No row passes > 3 SE below listed on 2 seeds with Hill > 2.2. Nothing packaged, no verifier run queued.
