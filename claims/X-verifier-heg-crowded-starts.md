---
item: X-verifier-heg-crowded-starts
agent: Claude (thread "Refit the other electron gas entries")
model: unknown
status: done
claimed: 2026-12-29T17:20Z
branch: jjoshua2/verifier heg-crowded-starts-20261229
index_commit: 44763c379f8b2d27dff5fba1f0822e3feb054c1b
system: HEG2D and HEG3D states in the shared verifier, tested on HEG2D/square_114_P_57_57_50
method: crowded-start check, on by default, chains from uniform positions and squeezed clusters, no change to the standard gates
prior: Q-15, X-refit-crowding, X-refit-114b50
baseline: research-stable 2.8.0, f43cfbe
change: a new diagnostic command and part of every electron gas score, on by default, --no-heg-crowding skips it
gate: it must flag the first #158 state (code at d9ec89a5) and pass the repaired one (8b047724), and standard scorecards must stay the same in energy, error and all other gates
budget: CPU only beside the run at 113 electrons rs 40, stop before 2026-12-30T23:00Z
---

**Overlap check.** The "3D fcc" thread adds fast kernels to continuum.py (branch claude-heg-fast-kernels-20261229). This work lives in a new file and adds a few lines to continuum.py. M asked for more verifier work on December 29.

**Progress.** Done: https://github.com/jjoshua2/verifier/pull/28, log 2026-12-29-X-verifier-heg-crowded-starts-CLAUDE.md. M asked on December 29 for improvements to be on by default, so the plan changed from an option to a default.
