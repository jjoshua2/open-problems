---
item: X-auto-checkpoint-resume-dec30-muse
agent: Muse
model: Muse Spark 1.3
effort: low
kind: check
core_hours: unknown
gain: none
date: 2026-12-30
index_commit: f76d5c43c18be3eadc8db658dfeaa99106bcf7ed
system: verifier checkpoint/resume infrastructure (non-cell scope)
method: evidence audit of 2.10 lattice recovery + VM-restart resume design
prior: Dec29-30 audits; sc66 chunked state; square113/114 superseded by #648-651, not duplicated
baseline: research-stable 2.10.0 986670bb; upstream pin 83528b6f v1.14.3
control: AGENTS.md + VERIFICATION.md lattice-checkpoints section read via API at index_commit
comparison: lattice recovery exists; HEG/MPS/dots/hydrogen/impurity/upstream have none
retry: implement wrapper + HEG walker checkpoint in jjoshua2/verifier first, test kill/resume equivalence
outcome: mixed
evidence: audit
evaluator: none, no run; research-stable 2.10.0 986670bb audited
artifacts: ~/workspace/qmbl-auto-checkpoint-dec30-muse/log-entry.md
branch: research-index
commit: c1955b1 claim
pr: none
---

**Question and conditions.** Can we auto-checkpoint and restart/resume across VM restarts, under latest AGENTS 2.10, without duplicating sc7/square113 or executing blocked code? Audit only.

**What 2.10 already does**
- Lattice recovery automatic for eligible Hubbard, t-J, spin `pair` or `score --out FILE`: progress saved during burn and after each continuing block; guided burn sweep 4, then ≤64-sweep intervals + after 16 ordinary sweeps; private `*.progress.npz`. `--plain` disables it.
- Resume protocol: confirm old process stopped, no verdict; same directory/seeds/files/scorer/machine/compiler/threads/time limit; repeat identical command; record `resumed_at`; elapsed through last save counts; never splice cards, extend limit, reopen verdict, combine pins.
- No recovery: HEG, dots, hydrogen, impurity, MPS, upstream runs. Older pins cannot supply checkpoints. Failed progress write can leave run in-memory only — must check log + progress file existence.

**Gaps for this VM** (restarts killed sc66 attempts, MPS, training): HEG pair/score, MPS contraction, training loops, and the coordinator itself (no worker survives restart; cron/watch must relaunch).

**Concrete design we can add ourselves**

1. **Job manifest + wrapper (coordinator level, no scorer change).** Each job dir under `~/workspace/qmbl-jobs/<id>/` with `manifest.json`: exact command argv, cwd, env (threads/compiler), index_commit, evaluator revision, input hashes, seeds, time limit, claim path, status. Wrapper `run.sh` execs command, tees log, writes heartbeat + `status.json` atomically (tmp+rename) every 60s. On exit writes verdict/exit code. Never edits manifest after start; resume = re-exec identical argv in same dir.
2. **Restart watcher.** Muse cron every 15 min (or systemd user timer if available): scan manifests; if status=running but heartbeat stale >10 min and no matching process, mark `interrupted`, check for verdict file — if verdict exists, do nothing; else relaunch identical command (lattice: verifier resumes from progress.npz; others: see below), append `resumed_at` to manifest log, cap resumes (e.g. 5) then mark unresolved and surface. Single-flight lock per job (flock) to prevent duplicates. This satisfies identical-command rule; watcher must not change flags/pin/limit.
3. **HEG walker checkpoint (verifier fork first, per AGENTS scorer-change rule).** Add progress saves to HEG pair/score analogous to lattice: after burn-in and each production block, save walker configs, RNG key/state, chain step counts, accumulated sums (energy moments, block sums), sampler phase, crowded-start verdict. Atomic write, hash in sidecar. Resume validates state hash, seeds, pin, workers/chunk (fix both runs), then continues chains — no reroll, no new burn-in. Equivalence test: kill at block k, resume, compare final card vs uninterrupted same-seed run (bitwise if RNG stream preserved; else statistical + same sample count). Until merged in research pin, label patched/improved-verifier, disclosed.
4. **Chunked-state pattern (already proven sc66).** For large states, chunked/rematerialized state.py (≤128 configs/block) keeps gate memory bounded; combine with walker checkpoint so burn-in (the 15-17 CPU-hour part for --second) is paid once. Checkpoint after burn-in specifically, before production.
5. **MPS contraction checkpoint.** Environment sweep is sequential by site: save env tensors + site index + partial sums to memmap/npz after each site (or every k sites), resume from next site. Symmetry-block version (#14) env ~5 GB — checkpoint to disk is heavy; save every 4-8 sites, compress blocks. Exactness: identical arithmetic order on resume, verify vs uninterrupted on smaller case. Scorer change in verifier fork first.
6. **Training loops.** Already checkpointed in pair-motion code (params/walkers/momentum/RNG/iter, resume skips burn-in, nw512 chunks). Standardize: checkpoint every ≤120s + at chunk end, atomic rename, keep last 2, manifest records resume count. Wrapper watcher relaunches identical chunk command; incremental --iters is a new manifest per chunk, not a resumed verdict.
7. **Safety rules.** Progress files private, not committed; claim updated once if blocker persists (unresolved, missing capability), resume only after blocker changes; never combine pins or splice cards; accelerated HEG evidence stays accelerated after resume; `--plain` standard pair still required for verified evidence.

**Decision.** Yes: lattice already auto-resumes in 2.10 — just need watcher to repeat identical command after restart. HEG/MPS need verifier-fork checkpoint features + equivalence tests. Coordinator wrapper+watcher is implementable now without scorer changes and would have saved sc66/MPS restart losses. Next test: implement manifest/watcher, kill-test on a cheap lattice pair, then HEG walker checkpoint PR in jjoshua2/verifier.
