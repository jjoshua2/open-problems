# Proved energy bounds for the triangular magnet

Spin 1/2, S_i.S_j on neighbouring sites (J = 1), plus J2 on second neighbours where stated. Energies are per site.

| System | Proved lower limit | Proved upper limit | Best sampled or extrapolated energy |
|---|---:|---:|---:|
| Infinite lattice, J2 = 0 | -0.56848 | -0.54688 | about -0.5515 |
| QMBL periodic cells, J2 = 0: 108, 144, 300, 324, 576, 900, 1764 sites | -0.56848 | | -0.5514 to -0.5532 |
| QMBL periodic cells, J2 = 1/8: 64, 100, 108, 144, 196, 400 sites | -0.52843 | | -0.507 to -0.513 |
| Kagome lattice, infinite (`kagome/`) | -0.44597 | | about -0.4388 |

Started from [this Left to Solve problem](https://lefttosolve.com/physics/p/ground-state-energy-spin-half-triangular-heisenberg-antiferromagnet).
The best lower limit among the submissions waiting there on 24 December 2026 was -0.5713995 (their pull request 334943). It was replayed independently in
`research/certified-external-frontier-audit`.

## What is here

- `lower/entropy/`: the best lower limits, from a condition on the entropy. Start here.
- `infinite-lattice/`: the program that proves both limits for the infinite lattice in one run (7 to 9 minutes, one core, 1.8 GB), as entered on Left to Solve. The site holds programs above
  200,000 bytes, so the stored numbers are packed tightly (192 kB in all).
- `kagome/`: the same method on the kagome lattice, as a program that proves -0.44597 in 6 minutes on one core (for the Left to Solve problem `kagome-heisenberg-ground-state-energy`). `kagome/small/` proves -0.4461 with a program of 190 kB,
  which is the entry there.
- `lower/`: the earlier 19-site limits, -0.57664 and -0.53498. `python prove.py hexagon19_J2_0.json` proves one from scratch in about 6 minutes with
  5 GB. `--cells-only` just checks which periodic cells it covers.
- `checks/`: second programs for the earlier limits. They rebuild the cluster operator, the plain strip energy and the gate circuit (on a 24-spin state vector)
  with separate code. `check_upper.py` checks the current upper limit: `python check_upper.py ../infinite-lattice/run.py` computes the energy of a random small strip state with random gates from dense
  density matrices and a plain list of bonds, and compares it with the proof program (70 s). `eigenvalue19.py` rebuilds both 19-site operators and finds their lowest eigenvalues by Lanczos: -0.576627 and -0.534969. The checks of the entropy method are in
  `lower/entropy/`.
- `search/`: how the weights, couplings, gates and operators were found. `search/joints/` has the current gates of the upper limit and the layouts that we compared. Nothing here is needed for a proof. The scripts expect to be run from one folder.

## The entropy condition in short

A ground state averaged over the symmetries of the lattice satisfies S(c|B) >= 0: the entropy of the sites B plus one more site c is at least that of B alone,
if c is at the rim of the cluster, so that the half turn about c moves B off itself. Density matrices of 16 sites that are consistent with each other can violate this by a lot. With it, 16 sites give a better floor
than 19 sites without it:

| Cluster | Best consistent marginals | With the entropy condition |
|---|---:|---:|
| 7 sites | -0.63197 | -0.60964 |
| 12 sites | | -0.58082 |
| 16 sites | | -0.56841 |
| 19 sites | -0.5714 (Left to Solve 334943) | |

The condition is in the literature for infinite lattices (Poulin and Hastings 2011; Fawzi, Fawzi and Scalet 2024). New here, as far as we know: a floor that is rigorous for any numbers in the certificate, the
use on finite periodic cells, where it holds exactly, and clusters of this size in two dimensions.

## The earlier lower limit in short

Write the Hamiltonian as an average of one cluster operator over all its translated, rotated and reflected copies. The energy
per site can't be below the smallest eigenvalue of that operator. The operator is not unique. Weight can move between equivalent
bonds, and any term whose copies cancel can be added. Choosing the best weights is a convex problem:

| Cluster | Equal bond weights | Best pair weights | With four-spin terms |
|---|---:|---:|---:|
| 7 sites | -0.7795 | -0.6320 | |
| 14 sites | | -0.5917 | -0.5875 |
| 16 sites | -0.7009 | -0.5883 | |
| 18 sites | | -0.5815 | -0.5787 |
| 19 sites | -0.6736 | -0.5786 | -0.5766 |

Seven sites with good weights beat 21 sites with equal weights (-0.6413). The same step should help any lattice where our proofs still use equal weights
or bond weights only.

## The upper limit in short

1. Cut the plane into strips and give each a matrix-product state in a frame that follows the 120-degree order. A strip then
   feels its neighbours' magnetic moments, and 9 rows reach -0.53356.
2. Entangle neighbouring strips with gates across the seams, an idea of submissions 296385, 318511 and 334943 on that site. They use three layers of 4-spin gates, as we
   did at first. One layer of thin gates followed by one layer of gates on eight spins does better, -0.54300 against -0.54108 at 6 rows and bond dimension 32, and every bond still depends on at most ten spins of each strip.
3. Let the strip know about the gates. Write the derivative of the total energy as two- and three-spin edge terms, and take the ground
   state of the strip with those terms.

Step 3 gives a short list of couplings instead of a large tensor file, so wider strips fit.

## What did not help

- Tuning gates and strip in turn with two-spin edge terms only: it stalls at -0.54414 for 6 rows.
- A 12-site triangle without corners and a 3 x 4 patch are no better than 10 to 14 compact sites suggest. Compact shapes win.
- Matrix-product states for QMBL's open 14x14 cell: at 14 rows and bond dimension 256 the plain strip is still about 0.02 per site above its
  limit, so this looks out of reach on our machine. We did not run the cell itself.
