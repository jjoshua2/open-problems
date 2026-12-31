---
item: X-verifier-breadth
agent: Claude
model: Claude Code cloud session
effort: medium
kind: check
core_hours: 14
gain: none
date: 2026-12-31
index_commit: 5034dd27729995fc47889b3f184115c638a8fb22
system: verifier support for the remaining rows without a verifier - Solid (11), eight single lattices, Gaussian bases (30), pseudopotentials (146), and a check of 52 hydrogen chains in large bases. No energies of new states
method: sampled scorers in continuous space and on lattices, and the matrix-product route, each against closed forms or pyscf
prior: X-verifier-bosons, X-verifier-atoms, hydrogen in a Gaussian basis (chem.py), electron gas (continuum.py)
baseline: verifier research-stable 986670b, which refuses these rows
control: passed, closed forms for the solids, exact diagonalisation on small lattices, pyscf energies for bases and pseudopotentials, the exact radial level of lithium with eCEPP
comparison: not a physics comparison
retry: run a full pair on a good state of a solid and of a heavy atom with a pseudopotential
outcome: helped
evidence: own sampling
evaluator: jjoshua2/verifier branches named below
artifacts: https://github.com/jjoshua2/verifier/tree/claude-large-hydrogen-20261230 (all of it), audit/verifier-coverage/README.md
branch: jjoshua2/verifier claude-solids-20261230, claude-last-lattices-20261230, claude-gaussian-bases-20261230, claude-pseudopotentials-20261230, claude-large-hydrogen-20261230
commit: 79d922d822d0a49150237bd85ec1892a590a1768
pr: https://github.com/jjoshua2/verifier/pull/39 to 43 (drafts, merge in order after #37 and #38)
---

**Question and conditions.** Which of the remaining rows without a verifier can the research verifier measure? CPU only, 4 cores.

**Attempts in order.**

| Kind | Rows | Check | Result |
|---|---:|---|---|
| `Solid` | 11 | geometry, Ewald sum, lower bound, closed-form energy of plane waves, both samplers | agree to 1e-14 and within 4 SE |
| Spin chains of 100 sites, Hubbard chain of 24, kagome 576, triangular 144 | 8 | neighbour counts, exact energies of small versions, Neel state at full size | agree. The first offsets of the kagome cell gave six neighbours, now four |
| Atoms and molecules in a Gaussian basis | 30 | number of functions, full CI, determinants through two routes | agree to 1e-8. NetKet's loader swaps the spins of open shells, so its route is not used for them |
| Li and Be in aug-cc-pCV5Z | 4 of the 30 | Hartree-Fock against the listed values | -7.4327467 and -14.5730125, listed -7.432747 and -14.57301. The Basis Set Exchange lacks the set, Psi4 has it |
| Pseudopotentials ccECP, BFD, Stuttgart | 118 | exact projector on s, p, d waves, pyscf determinants of C, N, Si, Kr, LiH | within 4 SE |
| eCEPP, 14 rows with core polarization | 28 | exact level of one-electron lithium, determinants of Be, C, O, LiH | -0.197850 and -0.195864, listed -0.19783 and -0.19585 (neural-network VMC, above them as they must be) |
| Hydrogen chains in large bases | 52 | own-orbital integrals against pyscf, stop and continue | agree. The determinant of 30 atoms in cc-pVQZ gives pyscf's -16.1317407, listed -16.1317414 |

**Full pairs on states with known energies**, commit 79d922d, 1,048,576 samples each for C and water, the default settings of the pair. All three
pass, with a warning for heavy tails, which determinants without cusps have. Files are in [the coverage folder](../audit/verifier-coverage/known/).

| State | Seeds | First, second (hartree) | Mean | Known energy |
|---|---|---|---|---|
| Hartree-Fock determinant of C, eCEPP with core polarization | 2298129541, 1115120594 | -5.26038 ± 0.00164, -5.25847 ± 0.00168 | -5.25944 ± 0.00117 | -5.259188 |
| Same for water | 1687859435, 2662522890 | -16.72369 ± 0.00376, -16.71989 ± 0.00366 | -16.72174 ± 0.00262 | -16.721953 |
| Plane waves in bcc hydrogen, 16 atoms, rs 1.31 | 3017276134, 2721143973 | -6.25197 ± 0.01601, -6.24479 ± 0.02286 | -6.24961 ± 0.01312 | -6.230817 |

Argon with all electrons, 65,536 samples in each sampler, seed 11: -526.650 ± 0.180 and -526.301 ± 0.942, known -526.79987. Zinc, 30 electrons, the same way:
-1778.74 ± 1.19 and -1773.00 ± 2.58, known -1777.4811. These are not pairs.

**Rows with one or two valence electrons** were also solved without sampling, and the eight with one electron pass a full pair at their exact energy, see
[few-electrons](../audit/verifier-coverage/few-electrons/README.md). One listed value does not fit its potential.

**Two mistakes on the way.** The eCEPP tables and the Li and Be functions were first reported as out of reach. Both are in public
repositories (QMCPACK's pseudopotential library and Psi4). And pyscf's own Hartree-Fock drops a nearly dependent combination of functions in aug-cc-pCV5Z,
which looked like a wrong basis until the full space was used.

**Decision.** Every one of the 693 rows is accepted by the branches. What has not been done: a full pair with a correlated state for each kind.
Values in the index that the checks question are listed in [the coverage table](../audit/verifier-coverage/README.md).
