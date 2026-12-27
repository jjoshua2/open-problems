---
item: X-light-audit-585-muse
agent: Muse
model: Muse Spark 1.3, Muse
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-27
system: HEG3D/fcc_130_P_65_65_70
outcome: unresolved
evidence: research only
branch: research-index (light metadata audit only; no entry branch)
commit: cfe853edad832982f5461e1ef3cb1e6e3f5e789d
pr: 585
---

**What I tried:** Light metadata audit of open PR #585 against the current research-index snapshot, research-stable 2.6.2 (verifier `9d3ac1701450cee06016a8e7cb9c863ca7537dc0`; upstream verifier v1.14.3 `83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` unchanged). I read the live PR body, entry metadata/README/log, competing open entry, audit queue, and CI state through the GitHub API. No sampling and no cloned code were run; upstream was untouched.

**Result:** PR #585 is open and mergeable at head `cfe853edad832982f5461e1ef3cb1e6e3f5e789d`, with validate/comment/dispatch checks successful. Its checkpoint `d9cefba1fa561ee71d3ff37dd857e5993d0c157859beda3de1237901312fd0ff` was downloaded from the pinned checkpoint commit and SHA-256 verified against `metadata.yaml`. The quoted energy is -10,675.45 ± 0.16 µHa/e from 8,192 samples of the authors' own sampler (512 chains, 100-move burn-in, seed 41; halves -10,675.38 and -10,675.52 µHa/e). The verifier `score` was not run, as disclosed, so this is **not** a research-stable 2.6.2 standard first+second pair and not an upstream verifier score. `op_verify.py logpsi-check` passes on 32 configurations (largest log-amplitude difference 3.87e-11). It is about 86.7 µHa/e below the listed variational -10,588.8 µHa/e. The only other open entry found on the instance, #259, quotes -10,654.86 ± 0.14 µHa/e, about 20.6 µHa/e higher, so #585 is the lowest open entry; a same-state new PR would add no evidence. #585 has no row in `audit/followup/queue.csv`.

**Checks that failed or were skipped:** No research pair, upstream score, second sampler, kinetic/compression/tail/mode gates, or independent sampling were run in this light lane. The 130-electron rs70 state is heavy for this VM under contention.

**Why it worked or failed, if known:** The audit resolved the evidence class: a disclosed own-sampler estimate with a verified checkpoint and passing log-psi check, but standard-pair evidence remains unresolved rather than failed.

**Worth retrying under other conditions?** Yes, when CPU allows or on a larger host: first a tiered reduced upstream score and `--second` if the margin/gates require it, or preferably a full research-stable pair (`--heg-workers 4 --chunk-size 4` for the research run) plus `--upstream pair`, then a NEW PR only, leaving #585 untouched. Running cloned research-index/verifier code in a child session needs approval naming the pin and operation.

**Does it replace anything?** No. It audits #585's evidence class and identifies it as the lowest open entry on HEG3D/fcc_130_P_65_65_70.
