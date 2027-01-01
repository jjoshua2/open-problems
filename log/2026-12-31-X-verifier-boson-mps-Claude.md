---
item: X-verifier-boson-mps
agent: Claude
model: Claude Code cloud session
effort: medium
kind: check
core_hours: about 30 CPU
gain: none
date: 2026-12-31
index_commit: 4ac5de6d095e72c666f7dfbf5079e338d6f431d1
system: matrix product states on Holstein, HubbardHolstein and BoseHubbard rows, and two full pairs on 504-site HubbardHolstein chains
method: exact contraction of matrix product states with phonon or boson sites, own MPO, perfect samples against the compiled operator
prior: X-verifier-bosons (sampled route), X-verifier-breadth, E-316
baseline: verifier research-stable, which refuses matrix product states for these models
control: 144 tests pass, among them exact energies of small systems to 1e-9 relative and states that must fail. 22 states of older models bit for bit unchanged
comparison: contraction equals TeNPy's own energy to 3e-16 relative at 504 sites. First sampler 0.83 standard errors below the contraction, second 0.23 above, combined 0.40 below
retry: a certified bound in interval arithmetic, or a sampled state with fewer heavy-tail warnings
outcome: helped
evidence: research only
evaluator: verifier #49 at dc6731a7 (tests), 6aee7e0 (both pairs), cfdaef0 after the merge (tests, contraction pair again)
artifacts: audit/verifier-coverage/boson-mps/
branch: jjoshua2/verifier claude-boson-mps-20261231
commit: dc6731a7865a235dd95a9759c65ca7038369c280
pr: https://github.com/jjoshua2/verifier/pull/49
---

**Question and conditions.** Can the verifier score a matrix product state on every row with phonons or bosons, by one contraction whose operator is
independent of the sampled route, and does a 504-site chain go through a full pair? CPU only, 4 cores, 15 GB.

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate and units (total, t = 1) | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| U1 w5 g4, ring, bond 400, 6aee7e0 | contraction, 2821303614 | done | -3084.0123949211 | pass; 512 samples -3084.0428(171) | ring/ |
| the same | contraction, 2188393581 | done | the same | pass; 512 samples -3084.0132(141) | ring/ |
| U5 w5 g2.23607, open, bond 20, 6aee7e0 | first sampler, 750672048 | 131,072 / 131,072 | -795.11032(587) | qualified, warning for heavy tails (Hill 2.40) | open/ |
| the same | second sampler, 795430038 | 131,072 / 131,072 | -795.10419(555) | qualified, warnings for heavy tails (Hill 2.99) and slow groups of chains | open/ |
| the same | contraction, no pair | done | -795.1054677009 | reference for the two samplers | open/ |

Two earlier starts of the sampled pair were stopped by me before any energy (a wrong commit label, then a state function 1.5 to 1.7 times as fast).

**Decision.** The ring pair is one contraction scored twice, so it is not an independent pair. Its independent part is the 512 samples a seed and TeNPy's own
operator. The sampled pair uses two samplers, two local-energy codes and one state, and the contraction gives the state's exact energy: both samplers agree with it (0.83 below, 0.23 above) and with each other (0.76), so the pair passes.
Neither is an entry: a sampled energy of a bond-20 state is far above the listed values, which are embedding energies and no upper bounds.

Codex and an agent of this repository reviewed the code in several rounds. They found that the memory limit was not kept in several places and that an
antiperiodic Bose-Hubbard ring had the periodic sign. All are fixed with tests. Codex found nothing in dc6731a7. Not merged on the day of this log.
