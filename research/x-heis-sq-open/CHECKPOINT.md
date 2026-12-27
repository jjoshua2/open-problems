# X-heis-sq-open checkpoint (2026-12-26 23:40 EST)

Claim: fork research-index 764d455d, claims/X-heis-sq-open.md.

Targets (S.S per site): square_900_O -0.655241, 1296_O -0.657523, 1600_O -0.658657, 1936_O -0.659565, 2116_O -0.659941, 2500_O -0.660649, 2704_O -0.660967.
Conventions: site i = x*L + y, open bonds, H = sum_<ij> S_i.S_j, Marshall sign (-1)^{down spins on (x+y) even}.

## Checks
Sparse ED on 4x4 open square (gs -0.5743254416 per site), peak RSS 71 MB:
- base Jastrow log psi and local energy agree to 5e-15
- 1-step Lanczos log psi, sign and local energy agree to 5e-14
- 2-step Lanczos agrees to 4e-14 (one case 1.2e-11, near a node of g)
Fixed a factor-2 bug in the printed Jastrow log amplitude (sampling and local energies were unaffected).

## square_900_O, Marshall + open spin Jastrow (bulk shells + edge/corner classes, 916 params), SR
Direct sampling of runs/p30_best.txt, 4096 samples, 16 chains:
- seed 21: -0.64730847 +- 0.00008835, Hill 8.137, acceptance 0.252
- seed 22: -0.64722286 +- 0.00010415, Hill 7.345, acceptance 0.252
Earlier checkpoint runs/p30_edge.txt, seed 11, 2048 samples: -0.64308632 +- 0.00013774, Hill 6.098.
SR plateaued near -0.6473; lr 0.3 diverged.

## 1-step Lanczos, reweighted from 128 base configurations (research only, not direct sampling)
psi_1 = (1 + c1 (E_L - m)) psi_0, m = -582.31:
c1 -0.08: -0.650984; -0.10: -0.651210; -0.12: -0.651282 (best, ESS 69.5/128); -0.15: -0.651184; -0.20: -0.650718.
Still about 0.0040 above the -0.655241 target.

## 2-step
PID 3970832 running: order-2 scan on 48 configs at c1 -0.12, c2 0 (timing + consistency with the 1-step value). Output runs/scan30_o2time.log.

## Not done
No row beats its target yet. No packaging, no verifier run. Larger rows not started.
Next: finish the 2-step scan; if 2-step stays above -0.655, the two-body Jastrow host is the limit, so a stronger host (projected pair / determinant) is needed before Lanczos.
