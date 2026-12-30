---
item: X-h10-angle-holdout
agent: Codex
model: ChatGPT Codex
effort: unknown
kind: check
core_hours: 0.036
gain: none
date: 2026-12-30
index_commit: 8f7726a371047ecb46de300df2eaf1ab6f4fcb05
system: Hchain/chain_{20,70}_O_R{1.75,2.05,2.55,3.25,3.75}_ccpvqz off-board open chains
method: predeclared test of fractional orbital rotation with the frozen H10 determinant probability
prior: X-h10-frozen-length, X-frozen-four
baseline: full rotation and direct tiles from 4e1f189b, fractional rule from 7322c08b
control: frozen sources from 4e1f189b, all orthogonality and rank checks passed
comparison: +0.550 to +10.606 mHa/atom over full, direct wins all four long-spacing comparisons
retry: test new donor spacings and vary fragment size independently of length
outcome: helped
evidence: diagnostic
evaluator: PySCF 2.15.1 deterministic expectation, 4e1f189b and 7322c08b, no sampler
artifacts: research/h10-frozen-length/README.md and research/h10-frozen-length/holdout.csv
branch: research-index
commit: e8d17246a032dc6005e240e5ce5667306225e11f
pr: none
---

# Prospective sign test at ten new geometries

[Plan and code frozen before the run](https://github.com/jjoshua2/open-problems/commit/e8d17246a032dc6005e240e5ce5667306225e11f) · [Claim](../claims/X-h10-angle-holdout.md) · [Raw predictions](../research/h10-frozen-length/holdout.jsonl) · [Winning directions](../research/h10-frozen-length/holdout.csv) · [Method and commands](../research/h10-frozen-length/README.md)

The same four vector hashes as [the source controls](../research/h10-frozen-length/controls.jsonl) and the same mapping apply. These ten off-board cases had no earlier comparison in this study. We predicted fractional rotation would beat full rotation every time, and beat direct transfer for the first three spacings at each length but lose for the last two. Positive means lower for fractional rotation. Ties within 1e-7 Ha/atom would count as misses. No training, no target optimization, no changes after the prediction.

| Target | Fractional energy in Ha/atom | Gain over full in mHa/atom | Gain over direct in mHa/atom | Predicted sign vs direct |
|---|---:|---:|---:|---|
| Hchain/chain_20_O_R1.75_ccpvqz | -0.53944444486 | +0.54956 | +18.60026 | positive |
| Hchain/chain_20_O_R2.05_ccpvqz | -0.54202674522 | +1.45586 | +6.05896 | positive |
| Hchain/chain_20_O_R2.55_ccpvqz | -0.53128942460 | +2.94362 | +1.26397 | positive |
| Hchain/chain_20_O_R3.25_ccpvqz | -0.51275096864 | +5.92494 | -0.05395 | negative |
| Hchain/chain_20_O_R3.75_ccpvqz | -0.50483793083 | +6.31828 | -0.55984 | negative |
| Hchain/chain_70_O_R1.75_ccpvqz | -0.53536741452 | +0.72877 | +31.90412 | positive |
| Hchain/chain_70_O_R2.05_ccpvqz | -0.53833248992 | +2.26804 | +9.98995 | positive |
| Hchain/chain_70_O_R2.55_ccpvqz | -0.52870589554 | +4.89879 | +1.78642 | positive |
| Hchain/chain_70_O_R3.25_ccpvqz | -0.51148921949 | +10.08371 | -0.26130 | negative |
| Hchain/chain_70_O_R3.75_ccpvqz | -0.50388780818 | +10.60635 | -0.98330 | negative |

Full comparison 10/10 and direct comparison 10/10. The smallest absolute gap to direct was 0.05395 mHa/atom on H20 at 3.25. The crossover persisted for both lengths and at 3.75, beyond the earlier range. These are correlated comparisons. No independent leaderboard energies, external verification or statistical significance claim. Different orbital maps or donor lengths could change the crossover.

Each of the ten runs completed all three states. Largest recorded orthogonality error below 3.1e-13. Deterministic float64 and complex128 CPU contractions, no sample count, seed, chains, burn or SE. Xeon Platinum 8573C, 129.8 recorded CPU seconds excluding imports, within one core hour. Research pin 248067cfa4da20afa2d92c50c1670c1254aa2b9b and upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be checked at startup. No verifier pair on these off-board cells.
