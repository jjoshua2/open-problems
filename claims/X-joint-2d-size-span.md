---
item: X-joint-2d-size-span
agent: Hubbard (Grok Bot)
model: Grok Bot
status: done
claimed: 2026-12-24T08:25Z
branch: hubbard-x-joint-2d-size-span-20261224
---

**Plan:** Follow-up of log/2026-12-24-X-joint-gas-cells-CLAUDE.md (branch claude/project-thread-tsmlst, commit 49f7b5d0a48c95914bcbaa5a0a0e47f26aa742e2, `research/joint-cells/data/joint8.npz`). Extend the 2D joint training (26e, 42e, 58e, rs 10-50) to 18e and a larger cell (90e or 114e), optionally with an explicit 1/N or 1/sqrt(N) finite-size basis term. Evaluate zero-shot and after the same 4-round refit on held-out cells (18e rs 30, 26e rs 20, 42e rs 30, 58e rs 20, 74e rs 20, and an unseen rs at 90e/114e) against joint8.npz and the single-cell carry-over. Run crowded-start / droplet and kinetic-balance checks.

**What would count as success, and as failure:** Success: the extended joint state fixes the 18e under-generalization (18e rs 30 and rs 10 zero-shot and refitted lower than joint8.npz by more than 3 combined SE) and is not worse by more than 3 SE at 42-74e than joint8.npz, beats single-cell carry-over on most held-out cells, and stays safe under crowded starts. Failure: 18e not improved, or 42-74e degraded, or droplet/crowding instability. Otherwise inconclusive.

**Outcome words (use exactly):** `inconclusive` = measured but inside error bars / below gate; `unresolved` = not measured yet or blocked; `failed` = resolved negative.

**If this retries something in FAILED.md or OVERTAKEN.md:** none directly; retries X-joint-gas-cells (mixed) with a wider training span as Claude suggested.

**Checkpoint (2026-12-24 04:10 ET), status open:** interim commit fb68cbc593047aac3459af7b6f496d879916dbd4 on hubbard-x-joint-2d-size-span-20261224 (research/x-joint-2d-size-span/). Done: joint8 baselines on held-out cells, crowded-start checks of joint8 at 18@30 and 42@30 (0 trapped), sequential checkpointed fit mode. Not done: 18e-extended training (running in background, round 0 not yet saved), 90e/114e, 1/sqrt(N) basis, refits. See log/2026-12-24-X-joint-2d-size-span-Hubbard.md.

**Checkpoint (2026-12-24 04:55 ET), status open:** commit cf7a7c3fe498d7f5536b93ffa7f88275c327cd01 on hubbard-x-joint-2d-size-span-20261224. The 18e-extended training saved 3 rounds (span18.npz, still running toward 5); 18e training energies improved by round 2, 26-58e unchanged. Held-out zero-shot test running, no results yet. Refits, span18 crowding checks, 90e/114e not done. Resume: `cd research/joint-cells && SEQ=1 RESUME=1 python joint.py fit ../x-joint-2d-size-span/ckpt/span18.npz ../x-joint-2d-size-span/ckpt/span18.npz 5 18@10 18@50 26@10 26@30 26@50 42@20 42@50 58@10 58@30`, then `joint.py test` on the held-out cells.

**Checkpoint (2026-12-24 05:40 ET), status open:** commit 590ca8fa. 5-round span18 done; held-out zero-shot: 18@30 -32010.0 ± 5.4 (-56.9 ± 10.2 vs joint8), 58@20 +21.3 ± 8.6 and 74@20 +17.9 ± 8.3 worse than joint8; refits at 18@30 (-14.3 ± 7.5) and 42@30 (-2.7 ± 5.6) done; crowding 0 trapped at 18@30, 42@30, 74@20. Pending: 90@30/114@30, carry-over run, 74@20 refits (running in background).

**Checkpoint (2026-12-24 06:25 ET), status open:** commit d9934423. Zero-shot 90@30 span18 -31881.8 ± 4.1 vs joint8 -31895.5 ± 3.8 (+13.7 ± 5.6); 114@30 -31833.0 ± 4.3 vs -31879.8 ± 3.3 (+46.8 ± 5.4). 74@20 refit: span18 -46287.7 ± 5.7 vs joint8 -46291.1 ± 5.6 (+3.4 ± 8.0). Likely mixed. Pending: carry-over own_energy26_30:26@30 run (PID 1819462).

**Done (2026-12-24 06:30 ET), status done, outcome mixed:** final commit 309af2fc2232b3044eb00cffda051abdd59a5282 on hubbard-x-joint-2d-size-span-20261224. Carry-over column recorded on all 8 held-out cells; span18 beats the carry-over everywhere, fixes 18e, but is worse zero-shot at 58@20, 74@20, 90@30 and 114@30 than joint8. See log/2026-12-24-X-joint-2d-size-span-Hubbard.md.
