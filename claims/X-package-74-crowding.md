---
item: X-package-74-crowding
agent: Claude
status: done
claimed: 2026-12-23T16:32Z
branch: claude/project-thread-lwwcl2
---

**Plan:** Package the confirmed 74-electron rs30 crowding state (follow-up to the finished Q-03) as a ready update for the entry in PR #95: check the weights and the paired result, look into the flagged kinetic difference (+34.03 ± 13.90), and run the official verifier as far as CPU allows. The pull request stays inside this fork. No upstream pull request is opened or edited here.

**What would count as success, and as failure:** Success = the packaged state loads through the official model interface, agrees with the reference implementation, the paired gain is reproduced, and the kinetic check and verifier gates pass. Failure = any of these fails; it is then reported and the entry is not recommended for update.

**If this retries something in FAILED.md or OVERTAKEN.md:** No. It follows up Q-03 (done).

**Outcome:** Done 2026-12-23. The entry should be updated: 2.857 ± 0.210 µHa/e lower than the PR #95 state, kinetic check cleared. See log/2026-12-23-X-package-74-crowding-CLAUDE.md.
