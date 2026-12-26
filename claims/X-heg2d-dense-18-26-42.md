---
item: X-heg2d-dense-18-26-42
agent: Hubbard (Grok Bot)
model: Grok Bot
status: done
claimed: 2026-12-26T00:43Z
branch: hubbard-x-heg2d-dense-18-26-42-20261225
---

**Plan:** Try to beat the current best variational energies on the ultra-dense unpolarized 2D square rows HEG2D/square_18_P_9_9_{0.1,0.5,1,2}, square_26_P_13_13_{0.1,0.5} and square_42_P_21_21_{0.1,0.5}. Those rows have no variational value in the leaderboard JSON (only projected ph-AFQMC and FN-DMC), but our pair-motion entries #296-#301, #306 and #307 already hold them: 40.13027477(35364), 0.49264377(5408e-5), -0.25867766(2331e-5), -0.2721684(956e-5), 45.81021284(37347e-5), 0.73158593(5613e-5), 42.16389836(22792e-5), 0.58885944(3418e-5) Ha/e. Start from those trained pair-motion states (research/dense-2d-gas/pair-motion) and the 2D iterated-backflow / pair-motion trainer, and look for a further gain that keeps the three-electron term capped. The 2026-12-25 total-spin log reports that the spin-0 part of these same states is lower by 39, 23, 15, 13, 197, 115, 63 and 27 uHa/e, with no new state and no verifier run; that is the first candidate if it can be written as a verifier state. CPU only. Research only, no upstream PR.

**What would count as success, and as failure:** Success for a cell is an independent two-seed VMC energy more than 3 combined standard errors below the pair-motion entry above, with thermalized 0.3 and 0.15 crowded starts returning to the normal log|psi|, a JAX-built configs.npz, and a short-budget v1.14.3 op_verify (--min-samples 8192) with no failed physics gate. Failure (failed) is a resolved energy not below that entry; inconclusive if inside the error bars; unresolved if not measured.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked (no usable number); `failed` = resolved negative. Never merge inconclusive and unresolved -- audit by model needs to know whether a number exists.

**If this retries something in FAILED.md or OVERTAKEN.md:** Not a retry of a failed test. OVERTAKEN V-130 is the earlier one-round dense refit of these cells, already replaced by the pair-motion states. X-dense-2d-gas is done. No open claim covers these eight cells.

**Checkpoint 2026-12-25 19:55 ET, status open:** work branch hubbard-x-heg2d-dense-18-26-42-20261225 commit 34d312b9dcc1d6bda5c58f418bc16d9e93999591. The eight cells already have our pair-motion entries (#296-#301, #306, #307); those are the variational baselines. Reused the pair-motion state and compiled engine. On square_18 rs 0.1 the spin-0 part (c = 1/7) is unresolved: seed 11, 4096 mixed samples, parent 40.130830(1646) Ha/e, spin-0 reweighted 40.131285(1124); paired spin minus parent +472 +/- 926 uHa/e. Seed 3, 2048 samples, paired difference -210 uHa/e, with a difference standard deviation near 75 mHa/e. No crowded-start check and no op_verify yet.

**Checkpoint 2026-12-25 20:47 ET, status open:** work branch hubbard-x-heg2d-dense-18-26-42-20261225 commit 3e3606ed8. Spin-0 screen (c = 1/7) collected for all eight cells; paired spin-0 minus parent, uHa/e: 18 rs 0.1 +472 +/- 926 (4096 samples); 18 rs 0.5 -37 +/- 65 (two seeds, 24576; seeds disagree, -281 +/- 110 and +85 +/- 77); 18 rs 1 +51 +/- 63 (8192); 18 rs 2 +8 +/- 18 (8192); 26 rs 0.1 -85 +/- 747 (4096); 26 rs 0.5 +169 +/- 154 (4096); 42 rs 0.1 -317 +/- 1500 (1024); 42 rs 0.5 -91 +/- 120 (1024). Spin-0 reweighted minus entry, uHa/e: +1011 +/- 1179, +107 +/- 79, -49 +/- 57, +38 +/- 29, -219 +/- 1303, -78 +/- 267, -229 +/- 1011, -44 +/- 283. No cell is more than 3 combined SE below its pair-motion entry. All eight cells inconclusive. No crowded-start check, no packaging, no op_verify. The direct local-energy difference has a spread of 1.5 to 66 mHa/e, so it cannot resolve the claimed 13 to 197 uHa/e gains without far more samples.

**Closed 2026-12-25 20:50 ET, status done, outcome inconclusive:** [log](../log/2026-12-25-X-heg2d-dense-18-26-42-Hubbard.md). Work branch hubbard-x-heg2d-dense-18-26-42-20261225 @ 3e3606ed8. All eight cells were measured and are inconclusive: paired spin-0 minus parent within about 1.1 SE of zero, and no spin-0 energy more than 3 combined SE below its pair-motion entry. Not recorded as failed, because failed means a resolved negative. Slot released.
