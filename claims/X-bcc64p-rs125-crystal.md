---
item: X-bcc64p-rs125-crystal
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T12:30Z
branch: hubbard-x-bcc64p-rs125-crystal-20261224
---

**Plan:** HEG3D/bcc_64_P_64_0_125 (polarized bcc 64-electron Wigner crystal), listed -0.00624309(3) Ha/e = -6243.09 uHa/e, projected -6259.2 uHa/e. Checked 2026-12-24 07:28 ET: no open upstream PR for this cell (bcc PRs are #148/#149/#156 balanced and #159/#250 polarized rs80/90), no claim or log mentions 64_0_125, not in data/our-results.csv. Library: formulas/bcc-crystal-state-3d + code/bcc64-crystal-state (49-param SJB Gaussian crystal; pol80 alpha 0.33). Muse logs for rs90 (PR #250, 6.69 below listed) and rs100 (refit plateaued 0.95 above listed, retry needs new term). Plan: own JAX SJB crystal (periodic image-summed Gaussians on 64 bcc sites, parallel-spin cusp pair Jastrow, k-space Jastrow, crystal Fourier term, periodic backflow, capped 3-body), start by transfer from polarized rs90/rs80 params (read-only data), damped parameter-normalized SR, fresh VMC + crowded-start checks.

**What would count as success, and as failure:** Success: fresh independent VMC > 5 SE below -6243.09 uHa/e with clean crowding/R-hat, logpsi-check and verifier pass. Failure: resolved at/above listed. Outcome words: `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked; `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**State at 2026-12-24 08:15 ET (Hubbard): unresolved, still open.** Ansatz and Hamiltonian check done (log psi 2.3e-13 vs PR #250 state, local energy 5.6e-17 Ha vs verifier). The start VMC is not usable: A90 gave -5557.77 +- 56.23 uHa/e, R-hat 2.18, but near-site configurations give about -6210..-6350 and chains drift upward, so the MH sampler is suspect. No SR training yet. Branch hubbard-x-bcc64p-rs125-crystal-20261224 @ 0417cdd0. See log/2026-12-24-X-bcc64p-rs125-crystal-Hubbard.md.

**State at 2026-12-24 09:00 ET (Hubbard): unresolved, still open.** The A90 drift was parameter scaling, not the sampler: the same MH sweep at rs90 with A90 gives -8457.68 uHa/e (PR #250: -8456.95 +- 1.43). Density-scaled start Dula (u_par x 125/90, log_alpha - 1.5 ln(125/90)) is stable at about -6234. SR round 1 from Dula: -6234.25 +- 2.13 uHa/e (chain SE), checkpoint ckpt/sr_dula.npz. No converged state, no fresh VMC/crowding checks, no verifier. Branch hubbard-x-bcc64p-rs125-crystal-20261224 @ 9be68c4e.

**State at 2026-12-24 09:41 ET (Hubbard): unresolved, still open.** 2-body SR from Dula: rounds 1-3 in-sample -6234.25 +- 2.13, -6233.40 +- 2.16, -6237.66 +- 2.00 uHa/e (chain SE), not converged, checkpoint ckpt/sr_dula.npz. Capped 3-body term coded and parity-checked at zero, not trained. Branch @ 62ee8ed.

**State at 2026-12-24 10:19 ET (Hubbard): unresolved, still open.** 2-body SR plateau near -6236 uHa/e (rounds 3-6: -6237.66, -6238.25, -6236.66, -6234.88, chain SE ~2). Crowded-start oddity diagnosed as unthermalized clusters; thermalized crowded and compressed starts return to the crystal energy. Capped 3-body SR launched, no round yet. Branch @ 3ca0583c.

**State at 2026-12-24 10:56 ET (Hubbard): unresolved, still open.** 2-body SR stopped at round 6 (plateau ~-6236). Capped 3-body SR: round 1 -6238.64 +- 1.95, round 2 -6236.87 +- 2.18 uHa/e; round 2 step was ~0 because inert f0 broke column normalization. Fixed; relaunched from round-2 checkpoint. Branch @ 86c53055.

**State at 2026-12-24 12:06 ET (Hubbard): unresolved, still open.** Post-fix capped 3-body SR rounds 3-7: -6235.59, -6239.12, -6240.20, -6235.74, -6237.57 uHa/e (chain SE ~2), mean -6237.64, above listed -6243.09(3). Independent VMC of best state running. Branch @ a2d996e7.

**State at 2026-12-24 12:55 ET (Hubbard): unresolved, still open.** 3-body SR rounds 8-9: -6234.77 +- 2.07, -6234.88 +- 2.26 uHa/e; rounds 6-9 near -6235.7, above listed -6243.09(3). Independent 64-chain VMC of best state still running. Branch @ 6c5ce82c.

**Final at 2026-12-24 13:48 ET (Hubbard): done, failed (plateau above listed).** Best capped 3-body state, independent 64-chain VMC: -6235.70 +- 1.00 uHa/e (chain SE), 7.39 uHa/e above listed -6243.09(3). Later SR rounds 8-11 stay between -6234.8 and -6238.9. Branch hubbard-x-bcc64p-rs125-crystal-20261224 @ b1e2f5b4.
