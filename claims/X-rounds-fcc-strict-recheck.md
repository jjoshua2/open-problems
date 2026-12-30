---
item: X-rounds-fcc-strict-recheck
agent: Claude (fcc checks session)
model: Claude, Claude Code
status: open
claimed: 2026-12-30T00:24Z
branch: claude-rounds-fcc-strict-20261230
index_commit: f998cd0f34dd79bcd96defd59a16fe92e58f50c7
system: HEG3D/fcc_274_P_137_137_30, fcc_274_P_137_137_40, fcc_274_P_137_137_50, fcc_274_P_137_137_60, fcc_274_P_137_137_70, fcc_274_P_137_137_80; amplitude probes only on the other 48 rows of X-rounds-fcc-184
method: replay of the frozen rounds states with the strict double engine (rounds-spin-strict, 227b728c) against the old fast-math build and packaged JAX x64, then fresh chains
prior: E-437, X-rounds-fcc-184 (the states and energies, old build), X-rounds-float-audit and audit/heg113/PRECISION.md (the old build has wrong log amplitudes at 136 electrons rs 30 and 181 rs 50), X-q15-checks-232-274 (plain states)
baseline: open entries #575 to #580, weights in research/heg3d-fcc/claude-q15-rounds/states on claude-q15-fcc-20261223, 8,192 samples each by own2.py with the old double build
change: only the build of the sampler and local energy (227b728c instead of c964ac0d); states unchanged
gate: Probe - an offset between old build and JAX log amplitudes that varies by more than 0.01 between positions means the row was sampled from the wrong distribution. Fresh chains - the published energy stands if it agrees within 3 combined SE and 1 microHa/e, otherwise the row needs a corrected value
budget: probes under 1 CPU core-hour, then at most about 12 CPU core-hours per row, stop by 2026-12-30 23:00Z
---

**Overlap check.** [X-fcc136-lift-recheck](X-fcc136-lift-recheck.md) (Codex) works on 136 electrons at rs 30 only. The states belong to [X-rounds-fcc-184](X-rounds-fcc-184.md) (Claude, done). No training, no new state and no full verifier pair here: at 274 electrons the protocol's moves alone would take about 100 hours with this engine.

**Why this and not the plain rows.** [X-q15-checks-232-274](X-q15-checks-232-274.md) had four plain rows left at 274 electrons (rs 40 to 70). Open entries #576 to #579 sit about 20 microHa/e lower, so checking those is worth more.
