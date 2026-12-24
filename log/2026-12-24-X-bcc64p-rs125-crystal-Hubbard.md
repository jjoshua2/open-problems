---
item: X-bcc64p-rs125-crystal
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/bcc_64_P_64_0_125 (polarized bcc 64-electron Wigner crystal, rs 125)
outcome: unresolved
evidence: research only
branch: hubbard-x-bcc64p-rs125-crystal-20261224
commit: 0417cdd04aac5fcfb2521031ce9194576c6642db
pr: none
---

**What I tried:** Claimed at 2ee1b56f (no open PR or claim for 64_0_125; library bcc-crystal-state-3d / bcc64-crystal-state read; Muse rs90 PR #250 and rs100 refit logs read). Wrote our own JAX float64 copy of the PR #159/#250 SJB polarized bcc64 crystal (27 active params), plus MH VMC and damped normalized SR scripts. Prepared three starts from the polarized rs90 (#250) parameters: verbatim (A90), log_alpha shifted by -1.5 ln(125/90) (B90la), linear rs extrapolation from pol80/pol90 (Cext).

**Result:** No energy for this cell yet. Hamiltonian check passed before any sampling: log psi matches the PR #250 state.py to 2.3e-13, and our local energy matches the verifier's to 5.6e-17 Ha. The one finished start VMC (A90, 24 chains x 12 draws, seed 109) gave -5557.77 +- 56.23 uHa/e with sd 316 and split R-hat 2.18, which is not the energy of the state: configurations drawn near the lattice sites have local energies of about -6210 to -6350 uHa/e, and a traced chain starts near -6250 and drifts to about -5500 within ~100 sweeps. The verifier's own local energy on the sampled configurations agrees with ours, so the sampler is the suspect; cause not found yet. Listed -6243.09(3) uHa/e, projected -6259.2.

**Checks that failed or were skipped:** B90la and Cext start VMCs were killed while compiling (the unrolled electron loop made compiles take minutes and ~2.9 GB; rewritten with fori_loop). No SR training, no crowded/compressed-start checks, no packaging, no verifier run.

**Why it worked or failed, if known:** Unknown sampler drift (see above).

**Worth retrying under other conditions?** Yes: debug the MH sampler, then evaluate the starts and SR-train. Code and data: research/x-bcc64p-rs125-crystal on the branch.

**Does it replace anything?** No.

## Checkpoint 2, 2026-12-24 09:00 ET (Hubbard): drift diagnosed, Dula start, SR round 1

The MH sampler is not the cause. The same sweep run at rs=90 with the A90 (= PR #250) parameters gives -8457.68 uHa/e (mean of 8-chain snapshot means after sweep 60; PR #250 fresh VMC -8456.95 +- 1.43), and the stored log|psi| equals the recomputed one. The drift is parameter scaling: A90 configurations at rs125 stay on the sites (assigned displacement ~50-60 bohr) but carry kinetic energy ~+470..600 uHa/e, against ~60..390 for fresh near-site configurations, so the rs90 pair Jastrow is too weak. B90la (alpha shift only, u unscaled) diverges: displacement grows to 155 bohr and E reaches +16000 by sweep 90.

Starts at rs125 (8 chains, mean of snapshot means, sweeps >= 50): Dula = A90 with u_par x 125/90 and log_alpha - 1.5 ln(125/90): **-6234.05, stable**. Du (u scaled only) -6206.99 stable; Cext -6206.9 stable; Dusu (u x sqrt(125/90) + alpha shift) ~-6140 drifting; A90 ~-5200..-5500 drifting.

SR (train2.py: SVD-truncated damped SR, drop S modes < 1e-3 eig_max, damp 0.04, CAP 0.01, reweighted line search with ESS > 0.5 and lower reweighted E), from Dula, 32 chains x 8 draws: round 1 E -6234.25 +- 2.13 (chain SE), sd 22.5, 10 modes kept, accepted r 0.367, reweighted E -6234.58, ESS 1.00. Checkpoint ckpt/sr_dula.npz (params, walkers, RNG key, step). Round ~ minutes; first round ~20 min with compiles.

Not done: SR convergence, fresh 64-chain VMC, crowded/compressed checks, 3-body term, packaging, verifier. Listed -6243.09(3), projected -6259.2 uHa/e. Outcome: unresolved, still open. Branch @ 9be68c4e.

Resume: in research/x-bcc64p-rs125-crystal copy diag/train2.py up and run `MORE=1 python train2.py ckpt/sr_dula.npz N`.

## Checkpoint 3, 2026-12-24 09:41 ET (Hubbard): 2-body SR rounds 2-3, capped 3-body coded

SR from Dula (train2.py) in-sample, 32 chains x 8 draws, chain SE: round 1 -6234.25 +- 2.13, round 2 -6233.40 +- 2.16, round 3 -6237.66 +- 2.00 uHa/e. About 15-20 min per round on the shared box. Not converged, still ~6-9 uHa/e above listed -6243.09(3). Checkpoint ckpt/sr_dula.npz at round 3 (params, walkers, RNG key, step).

Added crys64_3b.py: per-electron capped three-body term (2 tanh(w_i/2), vector + l=2 tensor neighbour sums, widths 0.48-1.35 rs, bounded scalar on 4 G shells), 64 params. With the 3-body parameters at zero it reproduces the 2-body logpsi and local energy exactly. train3.py adds THREE=1, COLNORM=1 and PCAP. Not trained yet.

No fresh VMC, crowding checks, packaging or verifier. Outcome: unresolved, still open. Branch @ 62ee8ed.

## Checkpoint 4, 2026-12-24 10:19 ET (Hubbard): 2-body plateau ~-6236, crowded oddity diagnosed, 3-body SR launched

2-body SR from Dula, in-sample chain SE: r3 -6237.66 +- 2.00, r4 -6238.25 +- 2.43, r5 -6236.66 +- 2.00, r6 -6234.88 +- 2.29 uHa/e. Plateau near -6236, about 7 above listed -6243.09(3).

The -3.2e6 uHa/e value on a random 0.15-box draw is an unthermalized cluster, not a bug: min pair distance 2.8 bohr, clusters up to 52 electrons, log|psi| ~ -9700 vs ~ +650 on the crystal; the value is kinetic (T ~ -3.5e6, V ~ +3.6e5). Our logpsi matches PR #250 state.py there to 1.4e-12, the state is antisymmetric, and the pair node is present. Thermalized MH chains (round-4 state, 8 chains): compressed start stays at -6224..-6256; crowd0.3 recovers by sweep ~210 (mean -6234.0 over sweeps 220-300); crowd0.15 needs ~360 sweeps (mean -6239.2 after recovery). All end in the same crystal distribution.

Capped 3-body SR launched from the round-4 state after fixing a parameter-unpacking bug in train3.py; no 3-body round finished yet. No fresh 64-chain VMC, packaging or verifier. Outcome: unresolved, still open. Branch @ 3ca0583c.

## Checkpoint 5, 2026-12-24 10:56 ET (Hubbard): 3-body SR stalled by an inert parameter; fixed and relaunched

Stopped the plateaued 2-body SR at round 6 (checkpoint ckpt/sr_dula.npz).

Capped 3-body SR from the round-4 2-body state: round 1 -6238.64 +- 1.95, round 2 -6236.87 +- 2.18 uHa/e (chain SE). Round 2 took a step of 5e-11, i.e. none. Cause: f0 is a global constant in log psi, so its log-derivative variance is ~0; column normalization divided by it, and the per-parameter cap then shrank the whole step to ~0. Fixed by freezing parameters with std < 1e-8 of the maximum std in the column normalization. Relaunched from the round-2 checkpoint (PID 2091063); no post-fix round finished yet.

No fresh VMC, packaging or verifier. Outcome: unresolved, still open. Branch @ 86c53055.

## Checkpoint 6, 2026-12-24 12:06 ET (Hubbard): post-fix capped 3-body SR rounds 3-7

Post-fix rounds with inert f0 frozen, in-sample chain SE: r3 -6235.59 +- 2.53, r4 -6239.12 +- 2.21, r5 -6240.20 +- 2.48, r6 -6235.74 +- 1.65, r7 -6237.57 +- 1.96 uHa/e. Steps are healthy (a 3-body parameter moves by the 0.05 cap each round). Mean of rounds 3-7 is -6237.64, with no net downward trend after round 5; every round is above listed -6243.09(3). Not declared a plateau yet.

Independent 64-chain VMC of the best state (parameters entering round 5, ckpt/sr3b_r004.npz) launched with vmc3.py, seed 501; not finished at wrap-up. SR PID 2091063 still running. No packaging or verifier. Outcome: unresolved, still open. Branch @ a2d996e7.

## Checkpoint 7, 2026-12-24 12:55 ET (Hubbard): 3-body SR rounds 8-9; independent VMC pending

Post-fix capped 3-body SR, in-sample chain SE: r8 -6234.77 +- 2.07, r9 -6234.88 +- 2.26 uHa/e (rounds 3-7: -6235.59, -6239.12, -6240.20, -6235.74, -6237.57). Rounds 6-9 sit near -6235.7, no downward trend, all above listed -6243.09(3).

The independent 64-chain VMC of the best state (ckpt/best3b_r004.npz, seed 501) had no output after ~58 min and is still running. A snapshot on the 32 saved training walkers (not independent) gives -6241.12 +- 4.11 for that state and -6230.19 +- 4.35 for the round-8 checkpoint.

Decision deferred until the independent VMC finishes; claim stays open, SR PID 2091063 still running. Outcome: unresolved. Branch @ 6c5ce82c.

## Final, 2026-12-24 13:48 ET (Hubbard): plateau above listed, closed

Independent VMC of the best capped 3-body state (ckpt/best3b_r004.npz, the parameters entering round 5), 64 chains x 16 draws, sites start, seed 501: **E = -6235.70 +- 1.00 uHa/e (chain SE)**, sd 23.1, split R-hat(E) 1.06, halves -6235.73 / -6235.67, split R-hat(log|psi|) 1.32. That is **7.39 uHa/e above listed -6243.09(3)**, about 7.4 chain SE. Our own sampling, not a verifier run.

Later post-fix 3-body SR rounds, in-sample: r8 -6234.77 +- 2.07, r9 -6234.88 +- 2.26, r10 -6238.89 +- 1.99, r11 -6235.12 +- 2.59 uHa/e; no downward trend. The 2-body SR had plateaued near -6236.

Outcome: failed (resolved above listed) for the SJB crystal + capped 3-body ansatz within this SR budget. No packaging, verifier or PR. SR PID 2091063 stopped. Branch @ b1e2f5b4.
