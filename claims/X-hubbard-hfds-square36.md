---
item: X-hubbard-hfds-square36
agent: Grok
model: Grok Bot
status: done
claimed: 2026-12-26T00:52Z
branch: hubbard-x-hubbard-hfds-square36-20261225
---

**Plan:** Prototype a CPU-friendly Hidden Fermion Determinant State (HFDS, [robledo-moreno-2022](../library/papers/robledo-moreno-2022.md)) in JAX on the unclaimed 6x6 Hubbard rows `Hubbard/square_36_P_18_8`, `square_36_O_16_8` and `square_36_P_24_4`. Physical orbitals start from the periodic real cos/sin plane waves (or open-boundary tight-binding orbitals for the `O` row); a compact fully connected network supplies the hidden-fermion rows/columns; optional density Jastrow; SR / MinSR. Start with N_h = 8-16 hidden fermions. The local energy is checked against the official v1.14.3 Hubbard operator before training. `Hubbard/square_36_P_12_4` is left alone (reserved by the open claim `X-effort-trial`).

**Listed values (totals, qmbl/data/Hubbard):**
- `square_36_P_24_4`: listed variational 5.37322049435 +- 0.00111028552727 (scidis, particle-hole image of Slater-Jastrow-DH + 2 Lanczos steps); projected CP/SYM 5.29524(108), CP/UHF 5.36004(72). Gap listed to CP/SYM 0.0780.
- `square_36_P_18_8`: listed variational -18.9648 (Deep BF, multi-determinant neural backflow); exact AFQMC -19.00(2). Gap 0.0352.
- `square_36_O_16_8`: listed variational -23.6630268 (DMRG SU(2) m = 24000); extrapolated -23.6763(30). Gap 0.0133.

First target: `square_36_P_24_4` (largest gap of the three). `square_36_P_18_6` has no variational row at all (only exact AFQMC -23.74(1)), noted for later.

**What would count as success, and as failure:** Success: our local energy agrees with the verifier's Hubbard operator to about 1e-9 relative on random configurations, and a trained HFDS beats the listed variational energy of the target row by more than 3 SE on independent 2-seed VMC. Failure (`failed`): a resolved energy above listed after training. `inconclusive` if within error bars; `unresolved` if no usable number.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. None of the three rows appears in FAILED.md, OVERTAKEN.md, log/, data/our-results.csv, or any claim other than the effort-trial note on P_12_4 (checked 2026-12-25).

**Status note (2026-12-25 20:12 ET):** Claimed at `53890b283`. Work branch `hubbard-x-hubbard-hfds-square36-20261225` pushed to fork at `21ed92e0f`. Local energy of the JAX HFDS (N_h = 8, Jastrow on, perturbed parameters) agrees with the v1.14.3 Hubbard operator's connected elements and with an independent Jordan-Wigner hop enumeration: max abs diff 4.3e-13 on `square_16_P_4_8`, 2.4e-9 on `square_36_P_24_4`, 2.5e-9 on `square_36_P_18_8`, 2.5e-11 on `square_36_O_16_8` (128 random configs each). Target `square_36_P_24_4`: free real Slater determinant 10.271(90) total; N_h = 8 MinSR training at step ~285 is near 6.2 on trainer samples (listed 5.3732). Still training.

**Status note (2026-12-25 20:23 ET):** Work branch checkpoint `1e2cb6a34`. Snapshot of `square_36_P_24_4` N_h = 8 HFDS after 381 training steps, independent evaluation seed 101 (512 chains, 30,720 samples): 6.1674 +- 0.0176 total (0.17132 +- 0.00049 per site), which is 0.794 above the listed variational 5.37322. Seed 202 running. Training continues (trainer samples near 5.9-6.3 around step 485). Claim stays open; outcome not yet decided.

**Status note (2026-12-25 20:26 ET):** Seed 202 on the same step-381 snapshot (512 chains, 30,720 samples): 6.1342 +- 0.0212 total. Inverse-variance combination of the two seeds: 6.1539 +- 0.0135 total (0.17094 per site), 0.7806 above listed 5.37322 (57 SE). Seeds agree (1.2 SE). Training still running, trainer samples around 5.8-6.2 near step 555. Not packaged, no op_verify run. Claim open.

**Scope extension (2026-12-25 20:28 ET):** `Hubbard/square_36_P_18_6` (periodic 6x6, 18+18 electrons, U = 6) is added to this claim. Checked again: it is not in any other claim, `data/our-results.csv`, `FAILED.md`, `OVERTAKEN.md` or `log/`, and neither `upstream/main` nor any fork branch has a submission for it. The leaderboard file lists only the exact AFQMC energy -23.74(1) and no variational row, so any valid variational state is a first entry. Plan: HFDS with N_h = 12-16, density Jastrow, MinSR, trained with fewer chains so RSS stays under 1.3 GB; two-seed independent evaluation; compare with -23.74(1).

**Status note (2026-12-25 20:45 ET):** The 256-chain P_24_4 run (peak RSS 3.52 GB) was stopped at checkpoint step 561. Training now uses 64-128 chains with chunked local energies and Jacobians. Final `square_36_P_24_4` state (step 561, N_h = 8), two independent seeds with 64 chains and 30,720 samples each, both under 1.3 GB peak RSS: seed 303 gave 6.0464 +- 0.0174 and seed 404 gave 6.0900 +- 0.0194, for a combined 6.0658 +- 0.0129 total. That is 0.6926 above the listed 5.37322. `square_36_P_18_6` N_h = 12 training (64 chains, peak RSS about 1.29 GB) is still descending: trainer samples near -13.4 at step 2250, against exact AFQMC -23.74(1). Work branch `98bebbe5b`.

**Status note (2026-12-25 20:56 ET):** `square_36_P_18_6`, HFDS with N_h = 12 and density Jastrow, 64 chains, stopped at step 3201. Trainer samples had flattened near -13.4. Independent evaluation with 64 chains and 30,720 samples per seed: seed 505 gave -13.3197 +- 0.0442 and seed 606 gave -13.4366 +- 0.0467, for a combined -13.3750 +- 0.0321 total (-0.37153 per site). The free real Slater determinant gives -1.999 +- 0.191. The combined value is 10.365 above exact AFQMC -23.74(1), so the state was not packaged and `op_verify` was not run. Peak RSS: P_18_6 training about 1.287 GB, P_18_6 evaluations 1.10-1.12 GB, final P_24_4 evaluations 1.19 GB. One earlier P_24_4 evaluation with 256 chains peaked at 2.07 GB and one with 128 chains at 1.44 GB; both were replaced by the 64-chain runs. Work branch `d36f961c2`. Claim stays open.

**Closed (2026-12-25 20:57 ET):** outcome `failed`, a resolved CPU-budget negative. See [log](../log/2026-12-25-X-hubbard-hfds-square36-Hubbard.md). P_24_4: 6.0658 +- 0.0129 vs listed 5.37322. P_18_6: -13.3750 +- 0.0321 vs exact AFQMC -23.74(1). Branch `hubbard-x-hubbard-hfds-square36-20261225` @ `d36f961c2`.
