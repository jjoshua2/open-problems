---
item: X-verifier-atoms
agent: Claude
model: Claude Code cloud session
effort: medium
kind: check
core_hours: 2
gain: none
date: 2026-12-30
index_commit: be4474f386d57330d883e0afa093ce7ba3bbb7db
system: verifier support for all-electron Atom and Molecule rows without a basis (286 instances), no energies of new states
method: continuous-space sampled scorer, moves scaled by the distance to the nuclei, two samplers and two kinetic calculations
prior: X-verifier-bosons, X-qdot-verifier (pattern), hydrogen in continuous space
baseline: verifier research-stable 986670b, which refuses these models
control: passed, one-electron ions of He, Ne and Zn score their exact energy with zero variance, pyscf Hartree-Fock determinants of Li, N and LiH within 4 sigma, helium pair agrees with its deterministic energy
comparison: not a physics comparison
retry: change it if a full pair on a heavy atom fails to mix
outcome: helped
evidence: own sampling
evaluator: jjoshua2/verifier branch claude-atoms-20261230
artifacts: https://github.com/jjoshua2/verifier/tree/claude-atoms-20261230, tests/test_atoms.py, audit/verifier-coverage/he
branch: jjoshua2/verifier claude-atoms-20261230
commit: 896dd81a2cecd75a25f73c59ddf8b74267d1fe17
pr: https://github.com/jjoshua2/verifier/pull/38 (draft)
---

**Question and conditions.** Can the research verifier measure the 286 rows with all electrons and no basis set? CPU only, 4 cores.

**Attempts in order.**

| State and evaluator pin | Sampler, seed, burn, chains, batch | Requested / completed | Estimate ± SE and units | Gates, warnings and diagnostics | Plan, card or error path |
|---|---|---|---|---|---|
| exp(-Z r) for He+, Ne9+, Zn29+ | both, 3, 4,000, 512 | 16,384 / all | exact, zero variance | pass | tests/test_atoms.py |
| exp(-a (r1 + r2)) for He and Ne8+ | both, 4, 4,000, 512 | 16,384 / all | within 4 SE of the closed form | pass | tests/test_atoms.py |
| Hartree-Fock determinants of Li, N, LiH, 6-31G | both, 7, 4,000, 512 | 65,536 / all | within 4 SE of pyscf | pass | tests/test_atoms.py |
| A well of width 1e-5 bohr at a nucleus | first, 6, 4,000, 512 | 16,384 / all | not used | first version of the compression maps **passed it**. The maps now reach 1e-8 bohr and refuse it | tests/test_atoms.py |
| Helium, Hylleraas function with 34 terms, solver energy -2.9037203972 | pair, seeds as in the state folder, 4,000, 512 | 1,048,576 each / all | -2.90374178 ± 0.0000164 and -2.90372181 ± 0.0000153 hartree | pass, tails warn in both | plan and state below |

**The helium state.** Polynomial of degree 5 in s = r1 + r2, t = r1 - r2 and u = r12, times exp(-2.2 s), with exact integrals. Its energy is
3.98e-6 above the exact -2.903724377. The pair agrees with it to 1.0 combined standard errors. It is a control and not an entry.

**Decision.** The 286 rows can be scored for research. The moves mix for light atoms. Nothing heavier than nitrogen with many electrons has been
sampled in full. Rows with a pseudopotential or a basis have their own code, see [the coverage table](../audit/verifier-coverage/README.md).
