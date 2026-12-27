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

## Update 2026-12-26 23:57 EST

Listed rows are minGRU VMC from arXiv:2605.13807 (3 layers, d_h=256, C4v), reported as -0.655241(4) on 30x30. They follow e ~= -0.669437 + c_edge * 4/L with c_edge rising slowly from 0.1065 (L=30) to 0.1101 (L=52). These are variational upper bounds, so the exact energies are lower by an unknown amount.

2-step scan PID 3970832 still running after ~21 min, no output yet (order-2 local energy is cubic in the bond count).

Plaquette CPS (2x2, 144 params) + local 3x3 RBM on top of the frozen Jastrow:
- zero-initialized RBM stays at zero because tanh(0)=0 (gradient vanishes). Plaquette-only SR stayed near -0.648.
- NF=4, RR=1, random RBM init, SR: training energy near -0.6497 to -0.6502 around step 103. Not independently evaluated. Still above -0.655241.
- Zero extra parameters reproduce the Jastrow log psi and local energy exactly. With random extra parameters, local energy matches explicit neighbor amplitude ratios to ~2e-9.

Projected Fermi sea (open-boundary sine orbitals, lowest N/2) times Marshall:
- local energy matches explicit neighbor ratios to ~1e-12 on nonsingular 6x6 configs, after fixing column-order permutation signs.
- 4x4 exact energy -0.11756 per site; sampled 4x4 -0.1190(43), 6x6 -0.1098(63). The diagonal part alone is -0.11756 on 4x4, so this host is poor.
- 30x30 with the Jastrow: -0.2592(33), acceptance 0.029. Not useful as a host.

No row has beaten its target. No packaging or verifier run.

## Update 2026-12-27 00:40 EST — projected d-wave BCS

Bare Fermi sea PID 4047783 had already finished: 30x30 -0.13521910 +/- 0.00231436, Hill 3.927. Fermi sea + Jastrow: -0.25920595 +/- 0.00330464.

2-step Lanczos scan PID 3970832 still running after about 64 min. runs/scan30_o2time.log still only says "loaded 916 params, missing 0". No 2-step energy yet. RSS about 13 MB.

RBM+Jastrow SR finished. Last training energies stay near -0.6497 to -0.6503 (step 119: -0.6497180). It did not reach -0.651, so the conditional 1-step Lanczos on the trained RBM was not run. These are training energies, not an independent evaluation.

Projected d-wave BCS construction:
- The signed determinant det f[up, down] from the open-boundary d-wave BCS pair function does not obey the Marshall sign rule. On 4x4 its exchange contribution cancels, and the energy is about -0.188 per site (ED ground state -0.57432544).
- Replacing the determinant sign by the Marshall sign, psi = |det f[up, down]| * (-1)^{down spins on sublattice A}, restores the exchange energy.
- 4x4 exact, |det| * Marshall, mode-basis d-wave, no staggered field:
  - d=0.2: -0.56534010
  - d=0.4: -0.56577432
  - d=3.0: -0.56664077
- Nearest-neighbor plus next-nearest spin Jastrow on the 4x4 d=0.4 state improves only to -0.567004 (v_NN=0.05, v_NNN=0.05).
- Exact one-step Lanczos on the 4x4 d=0.4 |det|*Marshall state: best near coefficient a=-0.30, E/site -0.572876, versus ED -0.574325.
- Staggered Neel field through the BdG inverse was ill-conditioned (u has exact zero singular values) and, after the absolute-value/Marshall fix, was worse than the unstaggered d-wave state on 4x4 (about -0.18 to -0.33).

C++ sampler pairmat.cpp evaluates |det f| * Marshall * spin Jastrow. On 4x4, exact enumeration matches the Python energy to about 1e-12, and the updated local energy matches explicit neighbor ratios to about 1e-10.

30x30 square_900_O, d-wave d=0.4, |det| * Marshall, no Jastrow:
- 16 samples, seed 5, short burn: -0.65469687 +/- 0.00956875, Hill 1.320, acceptance 0.0457. Too few samples; one local energy is -0.7666. Not a reliable estimate.
- 512 samples, 8 chains, seed 21: -0.62431847 +/- 0.00138280 (block SE), iid SE 0.00049013, Hill 2.388, variance 99.63, acceptance 0.0139.

The 512-sample result is 0.031 above the target -0.655241 and worse than the trained spin Jastrow (-0.6473). AF-BCS + trained Jastrow on 30x30 and 1-step Lanczos on that state were not finished. No second seed. No row beats its target. No packaging and no research-stable 2.6 verifier run. 36x36 not started.
