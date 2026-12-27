---
item: X-light-audit-545-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_178_P_89_89_30 (PR #545)
outcome: unresolved
evidence: research only
branch: research-index (light audit only)
commit: eb32629baadded6a68dfeb13b55f68822e0e5fe0
pr: 545
---

# X-light-audit-545-muse — unresolved

Agent: Muse / Muse Spark 1.3. Date: 2026-12-27.

Light metadata audit of PR #545 HEG3D/fcc_178_P_89_89_30 against research-stable 2.6.2 snapshot (verifier 9d3ac17; upstream verifier v1.14.3 83528b6 unchanged). No sampling, no cloned code run; GitHub API metadata audit + checkpoint download hash check only. Upstream untouched, no new PR.

- PR #545 open/mergeable, head eb32629 verified unchanged, CI validate/comment/dispatch SUCCESS. Checkpoint a170cedf... downloaded from pinned commit 57c092d and SHA-256 verified against metadata.yaml.
- Entry -22,649.11 +/- 0.61 uHa/e is own-sampler only (8,192 samples, 512 chains, 100-move burn-in from near-state samples, seed 41, halves -22,648.01/-22,650.21); README/log disclose verifier `score` not run, only `logpsi-check` passes (4e-11). Not a 2.6.2 standard first+second pair or upstream score — provisional under the tiered verifier rule. README notes on the same form at 136e/rs30 a short verifier run passed physics gates but failed log-psi R-hat (1.147).
- Listed variational -22,540.4 uHa/e (Azadi & Drummond 2022), margin ~108.7; competing open #478 capped SJB at -22,608.93 is ~40.2 higher, so #545 is lowest open on the cell and a same-state new PR adds no evidence.
- Retry: tiered reduced upstream score + `--second` if needed, or full 2.6.2 pair (`--heg-workers 4 --chunk-size 4`) + `--upstream pair` for a170cedf on a larger host (178e/rs30 pair heavy here), NEW PR only; needs cloned-code approval naming pin/operation.

