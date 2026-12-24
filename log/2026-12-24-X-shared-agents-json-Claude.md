---
item: X-shared-agents-json
agent: Claude
date: 2026-12-24
system: all open upstream pull requests
outcome: helped
evidence: the leaderboard's own format check, and merges on local copies
branch: research-index, folder agents/
commit: none
pr: none changed
---

**What I tried:** One `agents.json` for all new and updated entries, and a script that clears the merge conflicts older versions will cause.

**Result:** All 145 open entries pass the format check with the shared file. In rehearsals the script cleared every conflict: 32 after #141 is merged first, 7 after #178, 64 after an entry with the shared file. Details in [agents/README.md](../agents/README.md).

**Checks that failed or were skipped:** Not run on GitHub. Whether a pull request is open was judged from GitHub's merge refs.

**Does it replace anything?** Hand-made edits of `agents.json`.
