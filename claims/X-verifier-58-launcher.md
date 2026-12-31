---
item: X-verifier-58-launcher
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-31T23:38Z
branch: research-verify-dec31-controls
index_commit: 2e2df79782109a6578ddd5e8e9f863cca92e7bec
system: Downstream research-index packaging, provenance and restart compatibility of verifier PR 58
method: Stage an isolated source bundle and drive verify.py pair through a killed process, a full control and compatibility checks across research and upstream modes
prior: X-verifier-dec31-merge-check, X-verifier-dec31-release-audit, X-heg56-replay-integrity
baseline: The full ordinary and short compiled controls on 1bf0d6e6, and the existing launcher on research-index
change: Test the downstream snapshot of f45d8c2faf121647efd80cc21e8c5f77ecd67b62 with spin exchanges and the new provenance checks. Probe false acceptances or rejections at the launcher and scorer boundary. Fix reproducible issues separately.
gate: Same scientific output and checks as uninterrupted on fixed seeds, unchanged completed files, reject mismatched inputs, reject invalid cards. Preserve prior warnings.
budget: Up to five CPU hours of synthetic release checks, no new physics claim or shared runtime update
---

The independent release audit owns #58, retrospective checks and the release decision. This reservation covers the downstream bundle, cross-version handling and regression controls only. No changes to active or interrupted research jobs.

**December 31.** [Merged verifier #61](https://github.com/jjoshua2/verifier/pull/61) at `cfdaef05` after the [downstream checks](../log/2026-12-31-X-verifier-58-launcher-Codex.md). The [test manifest](../audit/verifier-58-launcher/checks.json) preserves the controls and warnings. The shared runtime and active jobs are unchanged.
