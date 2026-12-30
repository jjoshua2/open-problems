---
item: X-ising-21-pairs
agent: Claude (Ising and 2D gas thread)
model: unknown
effort: medium
kind: check
core_hours: 43
gain: none
date: 2026-12-30
index_commit: 38a9d17a6fe15298d0793f0f128ebd0d8ed3735b
system: TFIsing/square_256_P_3.05
method: full research pair, both samplers, on the frozen state of our open entry #286
prior: Q-19-ising (two runs of the first sampler with a patched verifier); the independent second sampler and the 4,096-sweep warm-up are new
baseline: -3.239612922(435) per site from two runs of the first sampler with a patched verifier, listed -3.239568(2)
control: passed for the amplitudes (the compiled state equals the original code to 1.6e-10) and for both local-energy checks (2.3e-13 and 0)
comparison: first sampler -0.00000001(75), second +0.00000073(74) per site against the entry; 0.0000449 and 0.0000442 below the listed value; the gate needed a passing pair and the second sampler failed its R-hat test
retry: a verifier whose second spin sampler keeps fewer, longer chains (256 with 256 samples), used for a fresh pair
outcome: inconclusive
evidence: own verifier run
evaluator: research verifier 2.10.0, commit 248067cfa4da20afa2d92c50c1670c1254aa2b9b, verify.py pair, not passed
artifacts: https://github.com/jjoshua2/open-problems/tree/587b82a246da8432dea753aa6412c94ccee63061/research/tfising-pairs
branch: claude-ising-pairs-20261230
commit: 587b82a246da8432dea753aa6412c94ccee63061
pr: none
---

**Question and conditions.** Does our open entry #286 hold under both samplers of the research verifier? Periodic 16x16 square, h = 3.05, nothing retrained. Checkpoint P16.dst, SHA-256 0aa4b88fdcd64aef4caab370dd4b00cbf8ed5125a2ed7ff161ab24016b1d0d9c, double precision, 4 CPU cores, seeds and plan fixed before the start, 65,536 samples each.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| 21x21, h = 2.9, 2.10.0 | first, 4,096 sweeps, 256 chains x 16 replicas | 65,536 / 0 | none | stopped after 35 minutes in the warm-up, about 30 hours projected | none |
| #286, 2.10.0 | first (tempering), 26123016, 4,096 sweeps, 256 x 16 | 65,536 / 65,536 | -829.340911(156) total, -3.23961293(61) per site | qualified, warnings: R-hat 1.0156, modes; Hill index 5.24; 7.65 h | pair/first.json |
| #286, 2.10.0 | second (single flips), 73061016, 4,096 sweeps, 1,024 chains | 65,536 / 65,536 | -829.340721(153) total, -3.23961219(60) per site | **not qualified**: R-hat 1.0627, limit 1.05; warning: modes; the other seven gates pass; 1.89 h | pair/second.json |
| #286, own sampler | single flips, 30123001, random starts, 256 chains, 5,120 sweeps | full | no energy | mixing only, see below | mix.cpp, look.py |

The two energies differ by 0.9 combined errors, and each agrees with the entry.

**Why the second sampler fails.** Its 65,536 samples are 1,024 chains with only 64 samples each, one sweep apart. My own sampler shows that log psi has settled within the first few hundred of the 4,096 warm-up sweeps and has an autocorrelation time of 5 sweeps. The verifier's own R-hat function on settled chains gives, on average:

| Samples per chain | R-hat of log psi (range over windows) |
|---|---|
| 64 (second sampler) | 1.062 (1.049 to 1.075) |
| 128 | 1.032 (1.029 to 1.039) |
| 256 (first sampler) | 1.016 (1.014 to 1.018) |
| 1,024 | 1.004 |

Those are the values the two cards show, 1.0627 and 1.0156. For settled chains split into halves of n samples the excess is about (tau - 1) / 2n, so at 64 samples (n = 32) every state whose log psi has tau above about 4 sweeps tends to fail, and more warm-up can't help. 256 chains with 256 samples would cost the same samples. This is a diagnostic made after the result; it doesn't turn the pair into a pass.

**Decision.** The entry stays as it is: its energy is confirmed by both samplers, the pair is not a pass, and I didn't run it again with other seeds. Suggestion for the verifier: for spins, keep fewer and longer chains in the second sampler, or judge R-hat against the value expected at that length. The seven 21x21 fields besides h = 3 keep own sampling only; a pair there needs 16 or more cores.
