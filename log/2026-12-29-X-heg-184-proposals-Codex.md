---
item: X-heg-184-proposals
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
core_hours: unknown (shared CPU, timings in linked JSON, no GPU)
gain: none
date: 2026-12-29
index_commit: a7a430ec4be1dc705dac9d069be79cbbd7df0e4d
system: HEG3D/fcc_184_P_161_23_80
method: Benchmark proposal and sampling throughput on the compiled HEG draft with both review fixes
prior: X-heg-184-throughput and X-heg-fast-kernel-option
baseline: Archived capped fcc state, 6.10 to 6.43 h projected for both samplers plus overhead
change: Reduce proposal cost at identical work and time both samplers including closing checks
gate: Zero sign or decision changes and intact accuracy checks. Target under four hours total
budget: Up to six CPU core hours for diagnostic slices. No production pair duplication
control: 89,856 selected proposals byte-identical to dense JAX. All window endpoints, counts, signs and retained energy components agree
comparison: Median 50-step draw time fell 54.85 to 9.56 ms. Four-worker paired projection 5.17 h dense and 5.32 h selected. Eight-worker replay probe 0.416 h per score
retry: Time full budget and closing gates on the intended CPU. Keep the accelerated label and both independent packaged checks
outcome: mixed
evidence: diagnostic
evaluator: Opt-in HEG draft ac5f9dfc. Research 2.9.1 at 0cc96966 remains separate
artifacts: audit/trained-gas/README.md and linked raw results
branch: gas-repair-review
commit: ac5f9dfc01a4da53007a0ee26512ba9f17aebae1
pr: https://github.com/jjoshua2/verifier/pull/20
---

Merged #16, #17 and #20 into verifier draft #14. Confirmed the resulting tree
matches the tested code. No change to the current research-stable pin.

| Diagnostic | Observed result |
|---|---|
| CPU x64 JAX 0.8.3, 128 chains, seeds 4101–4103, 50 and 184 steps | Same proposals and final samples. The first batch of every shape is guarded |
| 16 archived positions, eight replay workers, singleton chunks | Maximum reverse gap 2.34e−15 Ha and finite-difference gap 7.15e−7 Ha |
| Original four-worker and new eight-worker closing forecasts | 0.854 and 0.416 hours per score. Host load differed |
| 16 uniform-start tuning windows per sampler, seed 301004 | Same steps and acceptance as original. 3.50 h sensitivity estimate with eight replay workers |

[Longer timing](../audit/trained-gas/sustained.json) kept all 128 chains.
After 128 and 32 tuning windows, eight 184-move windows each with energies
gave a sequential subtotal of 3.14 h including the independent kinetic
projection. At the last observed tuning steps it becomes 3.14 h.
This excludes other gates, kernel build and persistence.

All budgets keep both samplers, 65,536 samples each, 184 moves per retained
draw and 256 independent packaged comparisons per sampler. No full-budget
pair was run. The earlier tiny mixing failures remain in the linked audit.
Do not infer faster production from draw timings or count a forecast as a score.

[Evidence, scripts and next test](../audit/trained-gas/README.md)
