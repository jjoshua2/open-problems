---
item: X-impurity-optimizer
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: 1.3
gain: 0.0000052754%
date: 2026-12-29
index_commit: beb27d84b3a0fe42574d5c55d6afec2eadea5f44
system: Impurity/TB-DMFT-SOC_9, Impurity/TB-DMFT-SOC_19, Impurity/TB-DMFT_9, Impurity/TB-DMFT_19
method: TeNPy endpoint grouping and research MPS replay
prior: X-impurity-soc-oracle, O-42, F-135, Q-07
baseline: dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2 with stock TeNPy graph and arms order
control: passed all 4096 basis columns for three layouts, 18 operator matrices and all three queued checkpoints at two new seeds
comparison: At equal sweep and bond limits the grouped solver used 52 to 77 percent less process CPU time. The higher-budget SOC 19 trial improved our previous total by 1.15936e-5. Deterministic contraction, no sampling SE
retry: Compare wings at a slightly higher bond cap against arms at matched CPU, with a different starting occupation. Compare contracted second moments and both parities before scaling up
outcome: helped
evidence: research only
evaluator: jjoshua2/verifier at 4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba
artifacts: research/impurity-optimizer/README.md, trials.csv, checks/, matrices.txt, connections.txt and residual.jsonl
branch: research/impurity-optimizer
commit: fd266616530f7526df44bcbd9a08809781626288
pr: https://github.com/jjoshua2/verifier/pull/5
---

[Question, budgets, table and decisions](../research/impurity-optimizer/README.md) · [15 solver attempts](../research/impurity-optimizer/trials.csv) · [Eight two-seed replays](../research/impurity-optimizer/checks/) · [16 independent diagnostic batches](../research/impurity-optimizer/residual.jsonl)

The new test moves the previous verification shortcut into the optimizer. Keep the channel order and compare against stock TeNPy. All three matched runs gave lower energies in less process CPU time. The best SOC 19 total is −219.76690555083042, a 5.43403e−6 gap to VarBench. The gain in the header is against our earlier SOC 19 trial at a smaller bond cap. It includes the increased budget. SOC 9 remains behind queued #84. None of the entry branches changed.

Both graphs were evaluated on every export. Each full pair additionally has two direct contractions and two batches of 512 independent Born samples from the same implementation, without chains or burn-in. Each entry replay disabled the optional second moment. All five pairs on our experimental states included it. The additional 16 batches at SOC 19 χ=192 gave a median sampled squared residual of just 11.5% of the contracted value. Use the direct second moment when judging convergence. The solver used about 0.74 CPU hours. Total cost including tests and checks is approximate. See the report for warnings and exact pins. Q-07 remains open.
