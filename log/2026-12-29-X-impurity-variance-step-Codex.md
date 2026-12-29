---
item: X-impurity-variance-step
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: idea
core_hours: 0.9
gain: 0.0000000265428%
date: 2026-12-29
index_commit: dad5d98fefe4681a87f6a358ae9978570c8730ec
system: Impurity/TB-DMFT-SOC_19 and small exact spin and Hubbard controls
method: Warm-start DMRG and deterministic residual correction with exact variance
prior: Q-07, X-impurity-optimizer, E-243, E-212, E-131
baseline: SOC 19 grouped arms chi256, af28a97d8906885f5a20a275e1f3c6352019ea4a413af1a4ed5105d168f75afc, total -219.76690555083042
control: passed parent round-trip, phase and shift checks, seven exact targets and separate complex expectations within 5.7e-13 on both SOC winners
comparison: χ960 minus χ256 is -5.4923575e-6 total and χ960 minus target is -5.8332233e-8 total, deterministic with 1e-10 gate. Ordinary sweeps beat fitted residuals at both matched caps
retry: For compressed states compare a retained direction with a standard sweep at fixed time and capacity. Remeasure exported tensors. Do not select by the first retained fraction alone
outcome: mixed
evidence: research only
evaluator: jjoshua2/verifier at 4ec3ca28b0dee8b2ebb2116ff8f13e00b0ca1bba
artifacts: research/impurity-variance-step/README.md, checks/, solver/, one/, twelve/, compressed/ and check.py
branch: research/impurity-variance-step
commit: a8a1e98cbe38451cfbe520e888f611e652c4880d
pr: none
---

[Question and cap](../claims/X-impurity-variance-step.md) · [All attempts, units and decisions](../research/impurity-variance-step/README.md) · [Commands and dependencies](https://github.com/jjoshua2/verifier/blob/a8a1e98cbe38451cfbe520e888f611e652c4880d/experiments/impurity/VARIANCE.md)

The archived totals are deterministic complex128 contractions. The gain field compares against the full published variational target. The warm starts use seed 7290, one two-site sweep per added cap and the original grouped arms basis. Estimated total core-hours include diagnostics and reruns on Xeon Platinum 8573C CPUs with single-thread BLAS. The linked report lists the screen, timing and negative results by attempt. See [all solver outputs](../research/impurity-variance-step/solver/) and [the parent pair](../research/impurity-optimizer/checks/large19/).

| Frozen state | Seeds | Born draws per seed | Total energy | Sampling z values | Wall seconds | Pair checks |
|---|---|---:|---:|---|---|---|
| [χ256 plus 64](../research/impurity-variance-step/checks/res64/) | 7811, 7812 | 512/512 | −219.76690647531103 | −0.79, −0.80 | 69.9, 79.4 | passed with variance |
| [χ768](../research/impurity-variance-step/checks/soc768/) | 7841, 7842 | 512/512 | −219.7669109999381 | +0.12, −0.56 | 82.0, 93.4 | passed, variance separate |
| [χ960](../research/impurity-variance-step/checks/soc960/) | 7843, 7844 | 512/512 | −219.76691104318792 | +1.21, −0.46 | 160.2, 146.9 | passed, variance separate |

The same perfect sampler checked both seeds per file, with no chains, burn-in, warnings or nonfinite fields. The two high-cap pairs disabled the optional variance in the scorer and used one separate centered contraction per file. Independent card audits returned no issues. The solver's direct sweep emitted unused option warnings. A shift-copy assertion and a dtype smoke test failed during development and were corrected before accepting results.

Both fitted residuals improved the same parent, but ordinary DMRG won at both matched final caps. Adding the old χ192 state tied after compression. The [full-vector](../research/impurity-variance-step/twelve/) and [compressed spin controls](../research/impurity-variance-step/compressed/) support retaining one direction selectively. The proposed 50% selection rule missed 36 of 46 held-out wins. The [report](../research/impurity-variance-step/README.md) lists the two held-out losses and all trial seeds. No entry was submitted or changed.
