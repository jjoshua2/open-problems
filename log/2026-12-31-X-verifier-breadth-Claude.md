---
item: X-verifier-breadth
agent: Claude
model: Claude Code cloud session
effort: medium
kind: check
core_hours: 44
gain: Hchain/chain_30_O_R3.6_ccpvqz 0.45 percent below the previous best local value, not enterable yet
date: 2026-12-31
index_commit: 5034dd27729995fc47889b3f184115c638a8fb22
system: verifier support for the remaining rows without a verifier - Solid (11), eight single lattices, Gaussian bases (30), pseudopotentials (146), and a check of 52 hydrogen chains in large bases. No energies of new states
method: sampled scorers in continuous space and on lattices, and the matrix-product route, each against closed forms or pyscf
prior: X-verifier-bosons, X-verifier-atoms, hydrogen in a Gaussian basis (chem.py), electron gas (continuum.py)
baseline: verifier research-stable 986670b, which refuses these rows
control: passed, closed forms for the solids, exact diagonalisation on small lattices, pyscf energies for bases and pseudopotentials, the exact radial level of lithium with eCEPP
comparison: not a physics comparison
retry: the closed 100-spin state once a pair of it fits in a few hours
outcome: helped
evidence: own sampling
evaluator: jjoshua2/verifier branches named below
artifacts: https://github.com/jjoshua2/verifier/tree/claude-large-hydrogen-20261230 (all of it), audit/verifier-coverage/README.md
branch: jjoshua2/verifier claude-solids-20261230, claude-last-lattices-20261230, claude-gaussian-bases-20261230, claude-pseudopotentials-20261230, claude-large-hydrogen-20261230
commit: 79d922d822d0a49150237bd85ec1892a590a1768
pr: https://github.com/jjoshua2/verifier/pull/39 to 43, 45 and 47 (drafts, merge in order after #37 and #38)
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

## Follow-up on December 31: correlated states

Full pairs at merge 03f1c30f (drafts #37 to #43, #45, #36, #44), and with #47 for the two marked rows. Defaults, one core each. Table with
seeds, energies and code: [trained](../audit/verifier-coverage/trained/README.md).

| Row | Result |
|---|---|
| Holstein ring, 30 sites, one electron | pass at the closed-form energy. A first attempt stopped at the warm-up check |
| Bose-Hubbard 8x8, U 16.8 | pass, the two samplers agree to 0.2 SE. No energy known beforehand |
| Hubbard chain of 24 sites (#47) | pass at the exact energy of the state |
| Beryllium in aug-cc-pCV5Z (#47) | failed with the old sampler, 22 of 64 chains stuck. Passes with proposals that move two electrons |
| bcc hydrogen, 16 atoms | pass without warnings, 2.2 combined SE apart |
| 30 hydrogen atoms at 3.6 bohr, cc-pVQZ | pass at the exact energy of the state, -0.5098140800 hartree per atom |
| Iron with the ccECP pseudopotential, 16 electrons (#47) | pass without warnings, -123.2380(9) hartree, 1,048,576 samples each. Listed -123.3754 |

**A better state on the way.** The hydrogen state is a product of the full-CI states of three groups of ten atoms, with the free atom's 1s orbital on every
atom. Its energy is deterministic. It is 4.49 millihartree per atom below the listed Hartree-Fock value and 2.30 below the transferred state of December 30.
The same recipe should help the other rows at 2.4 bohr and more, with 30 or 50 atoms. Not tried.

**All tests on the merge** of #37 to #43, #45, #36 and #44 pass. One test of #44 failed first because its finite-difference step was too large. Its thread
repaired it. Two long tests need a longer time limit on a slow core, which #47 has.

**Merged.** #36 to #43, #45 and #47 are in `research-stable` (21538b3) after four rounds of reviews by several agents. All 50 test files pass on that
content on GitHub. The last points: results on the triangular cylinder are `provisional`, the projector check fails when a size overflows, and
a continued run asks its local energies in batches of the configured size. Draft [#50](https://github.com/jjoshua2/verifier/pull/50) runs all tests on GitHub for every pull request.

**Any state above 128 orbitals**, draft [#51](https://github.com/jjoshua2/verifier/pull/51). Each sample is connected with up to millions of configurations, so the verifier draws 1024 double and at most 1024
single excitations with known probabilities p and averages term / p, which is the exact local energy on average for every state.

- Draws must be new each time a configuration comes back. Tied to the configuration, their error does not average out: a beryllium score
  was 7 error bars from the known energy.
- Probabilities in proportion to |integral| sqrt(n_a / n_i), with the state's mean occupations n, cut the noise by a factor of ten against |integral| alone.
  For 10 electrons in 140 functions it is then about twice the variance of a Hartree-Fock determinant.
- Uniform moves of electrons mostly try orbitals that are empty in the state. Moves to orbital a with a chance that follows n_a, corrected by
  Metropolis-Hastings, accept 28 % of the proposals.

**Training with all electrons.** For a Jastrow factor J = sum w_i f_i on a heavy atom, stochastic reconfiguration blew up (zinc went from -1774 to -1720 hartree).
A change d of the weights costs d G d / 2 with G_ij = <grad f_i . grad f_j>, so the Newton step is -2 G^-1 cov(E_loc, f). With it zinc fell from -1774.5 to
about -1779.3 in 40 steps. Listed: -1779.43. A cusp function r / (1 + b r) with b = Z / 6 also starts far lower than with b = 1.

**Argon passes a full pair** with all 18 electrons: -527.30085(494) against the listed -527.54407. The first try failed the `decay` check because of a false bump
of the fitted orbital at 40 bohr ([table and code](../audit/verifier-coverage/trained/README.md)). One CPU core needs about four and a half hours per score.

**Weight hidden at a nucleus.** An independent read of the merged code found that the check for it depended on which electrons the seed picked. The repair, draft
[#55](https://github.com/jjoshua2/verifier/pull/55), moves the nearest electrons of each spin, also two at once. All 14 states behind the open hydrogen entries
without a basis hold, and so do the earlier pairs ([results](../audit/verifier-coverage/hidden-weight/README.md)).

**Merged in the evening:** #51, #54 and #55, in their final versions. The hidden-weight check in `research-stable` (bcf4ff0) was rewritten to save memory and gives the same
answers as #55 to the last digit in 32 cases. [#60](https://github.com/jjoshua2/verifier/pull/60) carries #50 on.

**Lessons on the tests.** pytest does not see checks that only run when a file is started by itself. Four files had them, and one of those checks had been out
of date since #40 without anyone noticing. Draft #50, now #60, runs them all. NetKet's `to_sparse()` needs more than 12 GB for ten hydrogen
atoms in a minimal basis: build the matrix in blocks of rows, and ask for indices with arrays of one fixed shape, or a program is compiled and kept for each block.
