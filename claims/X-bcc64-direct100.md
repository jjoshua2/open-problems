---
item: X-bcc64-direct100
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-30T19:38Z
branch: gas-energy-headroom
index_commit: eca0ac495bd3ac40a043a49e611683f1bba980c3
system: HEG3D/bcc_64_P_64_0_100
method: Independent direct absolute energies of the frozen parent and joint fit, plus a prespecified paired cross-check in both directions. Fresh high precision run
prior: E-436, X-bcc64-long100, X-bcc64-parent100. Matched gain +0.07050 +/- 0.01839 microHa/e, older #457 uncertainty 0.063
baseline: Original #457 49f5be37 quoted -7696.383 +/- 0.063, joint 27afc17d. Listed -7680.3 +/- 0.2 microHa/e. Strict b306f836
change: Direct sampling on both states with separate seeds and fixed equal budgets. 32 jittered plus 32 uniform per state, standard mixed launch. Score own state every second block and alternate state every eighth block
gate: Direct gain above two combined larger chain or blocking errors, order R-hat below 1.01, kinetic and start comparisons within 3 SE and no failed diagnostics. Require positive paired checks both ways. Separately compare to quoted #457 and listed value. No pooling to rescue a miss
budget: Seeds 1006441 parent and 1006442 joint. 64 chains each by 4096 blocks of 4 drift plus 4 plain, 131072 direct energies each and 32768 cross-scores each. Report both halves, fixed stop, no changes to entries
---

**2026-12-30 20:36 UTC.** At least seven of 32 production chunks saved, including both densities and both starts. First saved direct log and energy indices passed alignment. No change to the pin or budget. Pause on non-finite values, signed or log mismatch, or failed position digest. Wait for all chunks and independent x64 checks before a decision.

**2026-12-30 22:31 UTC.** The original host went offline during production. At least 16/32 chunks were saved locally before access was lost. No estimate from that interrupted job. Restart from the reserved seeds on public CPU runners with the same checkpoint, source, estimator and fixed stop. Four OpenMP threads per bank, independent local build checks before scoring. Exclude all prior draws. Save per-bank evidence as Actions artifacts. Stop on failed native parity or incomplete budget.

**Closed.** Both paired directions favor the joint state. The fresh independent gain was +0.06706 ± 0.04113 µHa/e, below two combined errors. No replacement. [Log and evidence](../log/2026-12-30-X-bcc64-direct100-Codex.md).
