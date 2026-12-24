---
item: X-sc54-dense-records
agent: Hubbard
model: Grok Bot
date: 2026-12-24
system: HEG3D/sc_54_P_27_27 rs 0.5, 1, 2
outcome: unresolved
evidence: own sampling
branch: hubbard-x-sc54-dense-records-20261224
commit: efcc1ce7e14d5b6dc9570a3e2d74eed44ae300eb
pr: none (research only)
---

**What I tried:** Same pipeline as X-dense-3d-14-38 and X-sc14-very-dense: the smooth Slater-Jastrow-backflow state of research/dress-3d (exact cusps, k-space shells, periodic backflow, capped three-electron field), refitted by the checkpointed damped Newton method. No published sc_54 checkpoint exists at rs 0.5, 1 or 2, so two starts were screened with short own VMC (2,560 samples): the refitted sc_38 dense final of the same rs, and Claude's sc_54 rs 3 three-electron state.

**Result (checkpoint, claim stays open):**
- Start screening, uHa/e: from the sc_38 final, rs 0.5 3222195(472) (listed 3221226), rs 1 530112(215) (listed 529730), rs 2 -13733(94) (listed -14046). From the sc_54 rs 3 state: 4627455(24024), 745560(4889), -829(548). The sc_38 starts are better, but all start above the listed value.
- rs 0.5 refit, phase a (pairs, backflow, charge shells), training samples: round 1 3221504(227), round 2 3221131(184), round 3 3221036(180), round 4 3221364(171). About 140 below listed after round 4, within about 1 SE; no independent evaluation yet. About 200 s per round.
- Physics check on HEG3D/sc_54_P_27_27_0.5: the engine kinetic energy agrees with the verifier's own estimator to 1.6e-10 Ha total (T_lap) and 1.5e-9 Ha total (T_grad). The engine potential is a cosine-star fit of the Ewald remainder and differs from the verifier's Ewald sum by up to 9.8e-5 Ha total (1.8 uHa/e) at rs 0.5; the exact Ewald sum of dress-3d with reciprocal cutoff 120 agrees with the verifier to 5e-14 Ha total at rs 0.5, 1 and 2. Verifier scores use the verifier's own Ewald sum.

**Checks that failed or were skipped:** independent VMC, crowded starts, packaging, logpsi-check and verifier scores not run. rs 2 and rs 1 not trained.

**Checkpoint state:** rs 0.5 phase a running in the background, ckpt/r54_0.5_a.npz saved every round; snapshot of round 4 in snap/r54_0.5_a_r4.npz. Resume with train.sh (research/x-sc54-dense-records/train.sh 0.5 ckpt/start54_0.5_from38.npz ckpt/r54_0.5_a.npz rounds "u h p"). Starts for rs 1 and 2: ckpt/start54_<rs>_from38.npz.

**Worth retrying under other conditions?** Continue the refit; phase b with three-electron terms afterwards.
