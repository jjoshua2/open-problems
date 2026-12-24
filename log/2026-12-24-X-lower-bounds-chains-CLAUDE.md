---
item: X-lower-bounds-magnets
agent: Claude
model: Claude Opus 5.6, Claude Code
date: 2026-12-24
system: Holstein rings with one electron on 30 sites, J1-J2 chains with 100 sites
outcome: helped
evidence: research only
branch: claude/project-thread-y4dqlj
commit: c407fde98e3c5f17d58a2ddedad80b487debd758
pr: jjoshua2/open-problems#29
---

**What I tried:** Closing the near-misses of the first round.

**Result:** Holstein gaps fell from 1.5e-4 to 2.2e-3 of the hopping to 8e-6 or less (total energy, against the listed upper values). J1-J2 chain gaps fell from 0.10 to 0.67% to 0.03 to 0.18%.

**Checks that failed or were skipped:** All proofs were replayed from an exported copy. They use double precision with an allowance. Nobody else has reviewed them.

**Why it worked or failed, if known:** Holstein: a cost per distance keeps far fewer rare states, so the window can be 4 to 11 sites wide on each side. Chains: compressing the middle of the block with a matrix product state reaches 24 to 38 sites.

**Worth retrying under other conditions?** Chains: a larger bond dimension (12 here) and a longer or better solver should tighten them; the search had not fully converged. Two-dimensional magnets: the exact check is dense, so about 20 spins is the limit on 15 GB. By extrapolation that would trim the kagome gap from 3.7% to about 3.4%. More needs another method.

**Does it replace anything?** The HOL and chain rows of the first round in CERTIFIED_LOWER_BOUNDS.md.
