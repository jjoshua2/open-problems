# Local triangular order from Gaussian comparison

**Research proof with two bounded independent mathematical reviews • 2027-01-01 • HEG2D**

[Independent reviews](INDEPENDENT-REVIEW.md) found no obstruction to the local-rigidity and quantum-correction reductions, conditional on the exact cited OpenAI family 090 theorem/atomic construction. The reviewers independently inspected the pinned source theorem; neither built the complete Lean development nor established a finite numerical correction coefficient.

If the scaled electrostatic energy is close to its triangular minimum, nearly every point has six neighbors close to the right distance, at nearly 60° intervals. The estimate applies to the **original** point configuration, including arbitrarily close pairs. Combining it with a quantum trial gives local order in the dilute limit for compatible triangular boxes and for growing square boxes.

| Result | What it needs |
|---|---|
| [Defect fraction at most a constant times energy excess](RIGIDITY.md) for every fixed tolerance | OpenAI's sharp Gaussian minorant theorem, Poisson summation, and the subset and three-moment arguments here |
| [Quantum local order](QUANTUM.md) and a square-box upper error of order $N^{-1/2}$ in scaled units | Same input plus the project's localized trial, stretching and exact-size deletion |
| [Quadratic strain control](RIGIDITY.md#5-quadratic-cost-near-the-first-shell) and a positive quantum correction of order $r_s^{-3/2}$ Ha per electron above the classical reference | Also uses bounds on the **explicit** atomic representation and the divergence argument in [Section 2](QUANTUM.md#2-a-lower-bound-that-keeps-the-exact-classical-reference) |
| [Finite energy comparison](floors.csv) | The classical minimum and free Pauli filling alone improve 73 old smear baselines and **zero** of 73 best registered floors |

The quantum claims concern the pure periodic planar $1/r$ gas with uniform neutralizer, Hartree kinetic energy and specified spin populations. The correction is bracketed in order on compatible boxes with shortest scaled period $>3a$, and on square boxes in the thermodynamic-first dilute limit. The two energy terms must each have this order for sufficiently accurate states in the regimes specified in the proof. No numerical coefficient of the correction was found.

**Limits.** This does not prove long-range translational order, a common orientation, a transition density or a phase for a finite benchmark cell. Even the explicit fixed-tolerance constant at $\epsilon=.001$ is about $6.3\times10^{52}$. The result is asymptotic. The proof extensions have passed bounded independent source/logic screens, conditional on the external theorem; they have not undergone complete Lean formalization or formal external acceptance. No certified register, leaderboard row or submission was changed.

## What changed

The project's [earlier tagged-cell bound](../certified-heg2d-voronoi-six-facet-shape/README.md) guarantees at least 42.76% under its stated dilute-limit shape cuts. The [next approach](../five-physics-tests/wigner-peer/compactness.md) reaches a limiting fraction of one conditionally on the signed calibration associated with [Muratov and Simon](https://arxiv.org/abs/2612.00414v1). That prior route and its remaining hypotheses stand. The present argument reaches one for arbitrarily small fixed tolerances by a different route. It neither assumes nor checks the unresolved calibration. The earlier finite-density [square counterexample](../methods/planar-heg-classical-square-reserve-obstruction/README.md) satisfies weaker constraints with nonvanishing excess. It is consistent with this result.

The key step is to keep the full positive Fourier matrix in the Gaussian comparison. Test it on any subset of labels to bound the number whose **individual** Gaussian sums differ from the triangular values. Three scales then count neighbors via an elementary nonnegative polynomial. Using only the mean Gaussian sum would allow local deficits and surpluses to offset one another. The proof includes the regular self energy. A bare, unneutralized comparison of $1/r$ sums would diverge.

The comparison and atomic construction are credited to OpenAI. The localization, use of three moments, curvature extraction, quantum transfer and tests are project derivations. The energy floor itself has prior literature, including [Petrache–Serfaty](https://arxiv.org/abs/1908.09714) on the implication from universal optimality. No priority claim is made for the arguments here.

## Source review

Screened the [release catalogue](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/CONTENTS.md) of 821 manuscripts in 386 families by title and abstract for matches to the project's models. Detailed review focused on family 090. This was not a verification of the whole catalogue.

| Family | Decision |
|---|---|
| 090, triangular optimality | Use the [atomic minorant theorem](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/preprints/An-atomic-certificate-for-triangular-lattice-universal-optimality-September-26-2026/build/main.tex). In two dimensions the physical interaction is the $p=1$ Riesz case. A logarithmic Coulomb theorem alone would not suffice. |
| 221, diluted spin glasses, and 271, Heisenberg ferromagnets | Neither the random classical Ising pressure nor the low-temperature ferromagnetic result gives a frustrated quantum antiferromagnet ground-energy bound. |
| 262, matrix Lieb–Thirring, and 263, ionization | Potential leads for one-dimensional continuum comparisons or large-charge estimates. Need a controlled lattice reduction or explicit finite constants first. |
| 265, gapped square systems, and 268, Haldane gap | Uniqueness and a uniform global gap require proof in the target model. A spin-one chain theorem cannot supply those inputs for a frustrated two-dimensional magnet. |
| 269, Laughlin gap, and 278, Kohn–Sham counterexample | Different Hamiltonian or unspecified construction parameters. Neither yields a transferable QMBL state. |

OpenAI's [Lean scope](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/docs/090.md) includes the minorants. We inspected the [solution](https://github.com/openai/math/blob/a2bbc6fd79ca59f967fa6599169d1e688ca75185/lean/OAI/Analysis/Triangular/Main.lean), construction and definitions. The files in `ComparatorChallenges` are challenge statements. Their placeholders are not the solution proofs. [Source receipt](source-check.txt) records a textual scan of the 276 triangular Lean sources, mapping three challenges to solution files and a successful replay of the pinned Python checker. It checks finite blocks and bounds, not the entire analytic theorem. Lean, Lake and the comparator were not installed here.

## Replay

Tested in CPython 3.12.16 with NumPy 2.3.5 and SciPy 1.17.0. Run in this directory, with assertions enabled.

```sh
export OPENBLAS_NUM_THREADS=1
python3 -B checks.py
python3 -B floors.py
python3 -B stress.py
python3 -B field.py
python3 -B source_check.py /path/to/pinned/openai-math
sha256sum -c SHA256SUMS
```

For the last Python command use a clean trusted checkout of [a2bbc6f](https://github.com/openai/math/tree/a2bbc6fd79ca59f967fa6599169d1e688ca75185). It runs the published standard-library checker after verifying its hash. For the registry comparison use [this frozen CSV](https://github.com/jjoshua2/open-problems/blob/53851ebe0a3db6cea64dd7c7506e91b0f9748ea6/BEST_CERTIFIED_LOWER_BOUNDS.csv) at the repository root in a separate replay checkout. The script refuses a changed registry. The other inputs are [historical metadata and shell checks](../certified-heg2d-smear/README.md) and the [two-lane interval for the triangular constant](../certified-Wigner-corrected-scalar-calibration/RESULT.md).

[Recorded results](results.txt) separate the following tests.

- **Exact checks.** Rational inequalities for the shell count, polygon, scale, divergence and trial margins, plus 2,592 subset checks in a rational positive-semidefinite toy model. The latter exercises the algebra only.
- **Finite diagnostic.** At Gamma, fill each spin species on the reciprocal lattice. With $K$ the sum of occupied integer quadratic forms, the free kinetic contribution per particle is $2\pi K/(N r_s)^2$ on squares and $4\pi K/[\sqrt3(N r_s)^2]$ on triangular boxes. Add $w_A/(\sqrt\pi r_s)$. Exact rational enclosures compare this number with all 73 incumbents in Ha/e. The two integer endpoints in the CSV bound the **candidate formula**, not the true energy. Closest miss is square 57, fully polarized at $r_s=75$, by about 460.458 microhartree per electron. The implicit quantum lower constant in (6) has no numerical role in this test.
- **Numerical checks.** Ewald splitting at two parameters agrees with the Gaussian integral on eleven fixtures, including a short period with self images, a cluster and an incompatible square. Sorted prefix and suffix sums test the two extreme subsets for every cardinality at seven scales. A four-site deletion test exhausts each possible missing site. The cutoff field was checked by finite differences and period shifts, including collisions. Truncation and floating-point checks are diagnostics.
- **Failed first check.** A one-sided strain test at .01, .005 and .0025 failed a 0.2% agreement target. The two signs need not agree because a 90° rotation is not a triangular symmetry. We retained both signs and checked the even part against the derived coefficient $-w_A/4$. The one-sided values remain in the output.

## Review priorities

Independently check (1)–(3) with self images and the $N$ normalization. Then check the shell conversion and the square-box random deletion argument. The stronger quantum lower bound needs a separate audit of the uniform derivative estimate (4) and the treatment of large neighbor counts in the divergence estimate. A failed curvature step would leave the fixed-tolerance result intact.
