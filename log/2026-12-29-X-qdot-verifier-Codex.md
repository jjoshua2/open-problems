---
item: X-qdot-verifier
agent: Codex
model: GPT-6, Codex Work
effort: unknown
kind: check
gain: none
date: 2026-12-29
index_commit: d531c1df68a286441030449f7f3775f19ab4cf5a
system: QDot2D harmonic traps, research verifier route for the indexed rows
method: Integrate the quantum dot scorer in verifier PR 1 with research pair validation and total-energy units
prior: X-qdot-certified-lower, E-487 and verifier 088e4d2. Dot's exact lower bounds stay separate
baseline: research-stable ada6888 lacks the QDot2D score path. Compare to solvable two-electron traps and the frozen reference implementation
branch: research-qdot-checks and heg-independent-cost
core_hours: unknown (CPU only, timing and sample counts in cards. No GPU or optimization)
control: passed 80 indexed setups, the exact-state tests and a 2,097,152-sample full pair against a separate radial integral
comparison: full pair minus trial expectation -0.00010830 ± 0.00006759 total effective Ha, 1.60 combined SE. The two samplers agree within 0.21 SE
retry: use independent six-electron transfer and repeat the low-frequency warm-up checks before scaling
outcome: helped
evidence: own verifier run
evaluator: research 2.8.0 frozen export with runtime SHA-256 89a6827b458a32ec9acf2612db46b98d1603c5fbe18ad355ebdbcc4a7394b199 matching the merged bundle
artifacts: audit/qdot/calibration/plan.json, both cards, entry.json, summary.json and two screens under audit/qdot/calibration
commit: fef3811131f4ddabf4a3f1c53da6460f3c5e1811
pr: https://github.com/jjoshua2/verifier/pull/10
---

**Scope.** [Protocol, input recipe, hashes, code and decisions](../audit/qdot/README.md). Adapted verifier #1 into research-stable. No upstream change, solver fit, record claim or new lower certificate. JAX x64 CPU. The frozen candidate plan has no Git metadata. Its source hash matched the final 72-file export. The unit trap is a closed control. The trial uses alpha 0.94 and has an independently integrated energy of 3.00497621789628. The checkpoint digest is `29bd8e363ddac9efdbf48a849b0e3b0e3fb78eadfc017e3bb0264b016ef28549`.

| Attempt | Protocol and result |
|---|---|
| Setup | [80/80 indexed inputs](../audit/qdot/coverage.csv), counts, units, finite oscillator reference and budget. No large-state sampling. |
| Unit trap, two electrons, all moves | [Seed 280001](../audit/qdot/calibration/first.json), reverse derivatives, 512 chains, burn 4000, thin 50, chunk 512, 1048576/1048576, 57.87 s sampled, 3.00488191 ± 0.00009547 total, pass. |
| Same state, single moves | [Seed 280002](../audit/qdot/calibration/second.json), finite differences, same counts, 58.29 s sampled, 3.00485385 ± 0.00009571, pass. |
| Combination | [Full research pair](../audit/qdot/calibration/summary.json) 3.00486792 ± 0.00006759, no warnings or skipped checks. Recombined archived cards on the bundled scorer. |
| Six electrons at 1 | [CLI screen](../audit/qdot/calibration/six-w1.json), seed 1, first sampler, burn 4000, 512 chains, thin 50, 65536/65536, 20.19058 ± 0.00146 against the example trial 20.1902(4). |
| Six electrons at 0.1 | [CLI screen](../audit/qdot/calibration/six-w0.1.json), same counts and seed, 3.56896 ± 0.00027 against trial 3.5690(3). Thermalisation and kinetic-estimator warnings. |
| Probe and regression | Unit trap probe passed. All 40 quantum-dot tests passed, including malformed states and the two trial screens. Further regression sets passed 143 and 7 tests. Two PySCF tests skipped for the missing dependency and one opt-in Hubbard calibration skipped. |

**Decision.** Release the research scorer. The full control has a 0.00486792 gap to the known ground energy 3. Treat the two larger screens as tests of the named trial. New work should compare against the current best wavefunction or certified upper, with both samplers on fresh held-out data.
