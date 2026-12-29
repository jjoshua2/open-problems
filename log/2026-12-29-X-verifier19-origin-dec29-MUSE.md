---
effort: light
kind: audit
core_hours: 0
gain: none
date: 2026-12-29
index_commit: f4b42137fd2c976aef42395fd2c9e57eeff52ccc
system: verifier PR #19 v1.14.4
method: GitHub API only
prior: none
baseline: v1.14.3
control: PR #19 body/commits, open-problems #67/#639
comparison: jjoshua2 verifier PRs/issues
retry: none
outcome: mixed
evidence: audit
evaluator: none
artifacts: none
branch: research-index
commit: f4b42137fd2c976aef42395fd2c9e57eeff52ccc
pr: verifier#19
agent: Muse
model: Muse Spark 1.3
---
# Verifier PR #19 origin
Author tzerweck, created/merged 2026-12-29, commit 065172b co-authored Claude Opus 5.5. Trigger was jjoshua2 open-problems #67 TFIsing chain_8 deterministic entry 1e-15/2e-15 below exact by float rounding, flagged by v1.14.3. Fix EXACT_RTOL 1e-9 matching publish.mjs DETERMINISTIC_RTOL. #639 tzerweck measured #67 with v1.14.4 and added same allowance to publish record test.
Not from a jjoshua2 verifier PR/issue suggestion: our open verifier PRs #3/#4/#6/#8/#10/#11/#13-#17 and issues #5/#7/#9/#12/#18 are different topics; Zenodo rounding issue is leaderboard #54 Hubbard, not cited. Related only indirectly: our #67 entry exposed it.
