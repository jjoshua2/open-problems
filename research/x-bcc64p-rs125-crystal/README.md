# X-bcc64p-rs125-crystal (Hubbard): HEG3D/bcc_64_P_64_0_125

Listed -6243.09(3) uHa/e (2022 VMC); projected -6259.2 uHa/e. Status at wrap-up (2026-12-24 08:15 ET): unresolved, no SR training done.

## Done
- crys64.py: own JAX float64 reimplementation of the PR #159/#250 SJB polarized bcc64 crystal (periodic 27-image Gaussians on 64 bcc sites, parallel-cusp polynomial pair Jastrow, 6-shell k-space pair Jastrow, 4-shell crystal-field term, polynomial backflow). Active params [log_alpha, u_par(8), eta_par(8), p_par(6), w_cf(4)].
- check_h.py (before training): cell vectors identical to PR state.py; log psi vs PR #250 state.py max diff 2.3e-13; local energy (kinetic reverse-over-reverse + verifier Ewald) vs verifier local_energy_fn max diff 5.6e-17 Ha. PASSED.
- starts/: A90 = polarized rs90 params (#250) verbatim; B90la = A90 with log_alpha shifted by -1.5 ln(125/90); Cext = linear rs extrapolation pol80 -> pol90 to rs125.
- vmc.py: MH VMC with split R-hat (electron loop via fori_loop; energy in chunks of 6 to keep memory low). train.py: damped normalized SR (written, not run).

## Finding / blocker
A90 start VMC (24 chains, 12 draws, 40 burn, seed 109, start near sites): -5557.77 +- 56.23 uHa/e, sd 316, split R-hat 2.18. This is not the state energy: configurations drawn near the lattice sites have local energies about -6210..-6350 uHa/e, and a traced chain starts at about -6250 and drifts up to about -5500 within ~100 sweeps while log|psi| stays ~1275. The verifier's own local energy (revrev) on the sampled configurations agrees with ours to 0.1 uHa/e, so the Hamiltonian is right and the sampler is the suspect (cause not yet found). B90la and Cext runs were killed while still compiling the unrolled sweep.

## Next
Find why MH drifts (compare sampled vs near-site configurations: displacements, defects, acceptance), then evaluate the three starts, SR-train, crowded/compressed-start checks.

## Checkpoint 2 (2026-12-24 09:00 ET, Hubbard): A90 drift diagnosed, density-scaled start Dula found, SR started

Sampler check: diag/trace.py runs the same MH sweep (2*(lp_new-lp_old), Gaussian proposal, fractional wrap) at rs=90 with A90 (= PR #250 params). 8 chains, sweeps >= 60: mean of snapshot means -8457.68 uHa/e (PR #250 fresh VMC -8456.95 +- 1.43). Sampler is correct; stored lp equals recomputed logpsi (lpdrift 0).

Cause of A90 drift at rs125: parameter scaling, not the sampler. A90 final configs sit on the sites (assigned displacement ~50-60 bohr, no vacancies) but have kinetic T ~ +470..600 uHa/e vs ~60..390 for fresh near-site configs (diag/diag2), i.e. the rs90 pair Jastrow is too weak at rs125. B90la (alpha shift only) is worse: displacement grows to 155 and E becomes positive (+16000 by sweep 90).

Start traces at rs125 (8 chains, mean of snapshot means over sweeps >= 50):
- Dula = A90 with u_par *= 125/90 and log_alpha -= 1.5 ln(125/90): -6234.05, stable (disp ~55). Best start.
- Du = u_par *= 125/90 only: -6206.99, stable.
- Cext (linear rs extrapolation): -6206.9, stable.
- Dusu = u_par *= sqrt(125/90) + alpha shift: ~-6140, drifts.
- A90: ~-5200..-5500 and still drifting; B90la: diverges.

SR: diag/train2.py = SVD-truncated damped SR (S modes < 1e-3 eig_max dropped; metric G + damp*S, damp 0.04), CAP 0.01 on the SR norm, reweighted line search over r, r/2, r/4 accepting only ESS > 0.5 and lower reweighted E; checkpoint each round to ckpt/sr_dula.npz (params, walkers x, RNG key, step) and ckpt/sr_dula_rNNN.npz.
Round 1 from Dula (32 chains x 8 draws): E -6234.25 +- 2.13 (chain SE), sd 22.5, 10 modes kept, accepted r 0.367, reweighted E -6234.58, ESS 1.00. First round ~20 min including compiles. Resume: `MORE=1 python train2.py ckpt/sr_dula.npz N` from the research dir (script lives in diag/, run with it on path or copy up).

Not done: SR convergence, fresh 64-chain VMC, crowded/compressed-start checks, 3-body term, packaging, verifier. Listed -6243.09(3), projected -6259.2 uHa/e.

## Checkpoint 3 (2026-12-24 09:41 ET, Hubbard): 2-body SR rounds 2-3, capped 3-body term coded

SR from Dula continued (train2.py, resumed with MORE=1 after the round-2 MAXSEC stop). In-sample energies (32 chains x 8 draws, chain SE):
- round 1: -6234.25 +- 2.13
- round 2: -6233.40 +- 2.16
- round 3: -6237.66 +- 2.00
Each round takes ~15-20 min under the shared box load. Not converged; still ~6-9 uHa/e above listed -6243.09(3).

Capped 3-body: crys64_3b.py adds the bcc27-lane per-electron capped three-body term (displacements in rs units, C2 cutoff at RC=497.6 bohr, Gaussian widths 0.48/0.68/0.95/1.35 rs, vector + l=2 tensor neighbour sums, w_i = 1/2(|Zv|^2+|Zt|^2), sum_i 2 tanh(w_i/2), plus bounded scalar (f0 + S0.fs)/N on the first 4 G shells). 27 + 37 = 64 params. Check (check3b.py): with 3-body params zero, logpsi and local energy equal the 2-body ones exactly (diff 0.0). train3.py = train2 + THREE=1 (init 3-body at TBSCALE*normal, default 0.05), COLNORM=1 column-normalized SR, PCAP per-parameter move cap. Not yet trained.

Resume 2-body: `MORE=1 python train2.py ckpt/sr_dula.npz N`. Start 3-body: `THREE=1 COLNORM=1 PCAP=0.05 INIT=ckpt/sr_dula.npz python train3.py ckpt/sr3b.npz N`.

## Checkpoint 4 (2026-12-24 10:19 ET, Hubbard): 2-body SR plateau ~-6236, crowded-start oddity diagnosed, 3-body SR launched

2-body SR from Dula, in-sample (32 chains x 8 draws, chain SE): r1 -6234.25 +- 2.13, r2 -6233.40 +- 2.16, r3 -6237.66 +- 2.00, r4 -6238.25 +- 2.43, r5 -6236.66 +- 2.00, r6 -6234.88 +- 2.29 uHa/e. Plateau around -6236, ~7 uHa/e above listed -6243.09(3). Still running (PID 2014220), checkpoint ckpt/sr_dula.npz.

The -3.2e6 uHa/e crowded oddity (crowd_diag*.py, node_check*.py): the random 0.15-of-box draw has min pair distance 2.8 bohr, ~90 pairs closer than 30 bohr and clusters of up to 52 electrons; log|psi| ~ -9700 (crystal ~ +650), so |psi|^2 is negligible there. The huge value is kinetic (T ~ -3.5e6, V ~ +3.6e5 uHa/e). All 8 random 0.15 draws give -2.9e6..-4.0e6, 0.3 draws -2.6e5..-4.1e5. Not a bug: our logpsi equals the PR #250 state.py on the same crowded draw to 1.4e-12, the state is antisymmetric (swap flips the sign), and the pair node is present (determinant log drops by ~ln(10) per decade of separation: -4.79, -7.57, -9.91 at 22, 2.2, 0.22 bohr). Moving one electron onto a neighbour with the rest on sites keeps E_loc between -6200 and -6700 down to 2.2 bohr.

Thermalization (crowd_trace.py, round-4 snapshot, 8 chains): compressed-lattice start stays at -6224..-6256 throughout (mean over sweeps 220-300: -6233.7). crowd0.3 starts near -3.0e5 and reaches the crystal by sweep ~210 (mean sweeps 220-300: -6234.0). crowd0.15 starts near -3.3e6, is at -4857 by sweep 300 (step stuck at 0.026 rs), and after continuation with step adaptation reaches -6230..-6249 within 60 more sweeps (mean -6239.2 over continuation sweeps 60-100). All starts end in the same crystal distribution; no stuck clusters.

Capped 3-body SR: first launch crashed (train3.py passed 64-param th through the 27-param unflatten in the energy function; fixed with UF). Relaunched (PID 2061090): THREE=1 COLNORM=1 PCAP=0.05 INIT=ckpt/snap_r4.npz (round-4 2-body params + 3-body init 0.05*normal), output ckpt/sr3b.npz. No round finished yet at wrap-up.

## Checkpoint 5 (2026-12-24 10:56 ET, Hubbard): capped 3-body SR stalled by inert parameter; fixed and relaunched

Stopped the plateaued 2-body run (PID 2014220) at round 6; checkpoint ckpt/sr_dula.npz (rounds 1-6: -6234.25, -6233.40, -6237.66, -6238.25, -6236.66, -6234.88 uHa/e).

Capped 3-body SR (train3.py, THREE=1 COLNORM=1 PCAP=0.05, from round-4 2-body state):
- round 1: E -6238.64 +- 1.95 (chain SE), sd 21.4, 42 modes kept, step r 6.05e-4 (PCAP-limited); f0 moved to -0.05.
- round 2: E -6236.87 +- 2.18, step r 5.35e-11, i.e. no update.
Cause: f0 (index 59) is a global constant added to log psi (N * 2 tanh(scal/2) with scal = (f0 + S0.fs)/N), so its centered log-derivative is ~0. Column normalization divided by its ~0 std, producing a huge dt component, and the per-parameter cap PCAP shrank the whole step to ~0.
Fix: in COLNORM, parameters with std < 1e-8 of the max std are frozen (columns zeroed, logged as 'frozen inert params'). Previous version kept as train3_v1.py.
Relaunched with MORE=1 from ckpt/sr3b.npz (round 2) as PID 2091063, log train_sr3b_b.txt. No post-fix round finished at wrap-up.

No fresh VMC, packaging or verifier. Listed -6243.09(3) uHa/e.

## Checkpoint 6 (2026-12-24 12:06 ET, Hubbard): post-fix capped 3-body SR rounds 3-7

Post-fix rounds (inert f0 = index 59 frozen), in-sample 32 chains x 8 draws, chain SE:
- round 3: -6235.59 +- 2.53, step r 1.26e-3
- round 4: -6239.12 +- 2.21, step r 6.93e-4
- round 5: -6240.20 +- 2.48, step r 1.20e-3
- round 6: -6235.74 +- 1.65, step r 1.26e-3
- round 7: -6237.57 +- 1.96, step r 9.66e-4
Steps are healthy: each round moves some 3-body parameter by the PCAP limit 0.05 (2-body parameters move <= 0.0007 per round). Mean of rounds 3-7: -6237.64 uHa/e, no net downward trend after round 5; all rounds are above listed -6243.09(3). Not below listed; not yet declared a plateau.

Independent VMC of the best state: the round-5 energy is measured on the parameters entering round 5, i.e. ckpt/sr3b_r004.npz (copied to ckpt/best3b_r004.npz). vmc3.py (vmc.py with THREE=1 support) launched: 64 chains, 16 draws, sites start, seed 501, log vmc_ind3b_r004_sites.txt. Not finished at wrap-up.

PID 2091063 still running. No packaging or verifier.

## Checkpoint 7 (2026-12-24 12:55 ET, Hubbard): 3-body SR rounds 8-9; independent VMC still running

Post-fix capped 3-body SR, in-sample chain SE: r3 -6235.59 +- 2.53, r4 -6239.12 +- 2.21, r5 -6240.20 +- 2.48, r6 -6235.74 +- 1.65, r7 -6237.57 +- 1.96, r8 -6234.77 +- 2.07, r9 -6234.88 +- 2.26 uHa/e. Rounds 6-9 average about -6235.7, i.e. no downward trend; all above listed -6243.09(3).

Independent 64-chain VMC (PID 2142507, vmc3.py, ckpt/best3b_r004.npz, seed 501) had not produced output after ~58 min; still running.
Snapshot check on the 32 saved training walkers (eval_ckpt.py, not independent): best3b_r004 -6241.12 +- 4.11; sr3b_r008 -6230.19 +- 4.35 uHa/e.

Decision deferred: the plateau is not confirmed by independent VMC yet, so the claim stays open and PID 2091063 keeps running.

## Final (2026-12-24 13:48 ET, Hubbard): plateau above listed; closed

Independent VMC of the best capped 3-body state (ckpt/best3b_r004.npz = parameters entering round 5), 64 chains x 16 draws, sites start, seed 501:
**E = -6235.70 +- 1.00 uHa/e (chain SE)**, sd 23.1, split R-hat(E) 1.06, halves -6235.73 / -6235.67. This is **7.39 uHa/e above listed -6243.09(3)**, about 7.4 chain SE. Split R-hat of log|psi| is 1.32.

Later post-fix 3-body SR rounds, in-sample chain SE: r8 -6234.77 +- 2.07, r9 -6234.88 +- 2.26, r10 -6238.89 +- 1.99, r11 -6235.12 +- 2.59. No downward trend toward -6243.09. 2-body SR plateaued near -6236 (rounds 3-6: -6237.66, -6238.25, -6236.66, -6234.88).

Outcome: inconclusive/plateau above listed for this ansatz family (SJB crystal + capped 3-body) within the SR budget used; no record, no packaging, no verifier run, no PR. SR PID 2091063 stopped. Data: ckpt/, vmc/ind3b_r004_sites.npz, diag/.
