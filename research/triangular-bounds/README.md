# Proved energy bounds for the triangular magnet

Spin 1/2, S_i.S_j on neighbouring sites (J = 1), plus J2 on second neighbours where stated. Energies are per site.

| System | Proved lower limit | Proved upper limit | Best sampled or extrapolated energy |
|---|---:|---:|---:|
| Infinite lattice, J2 = 0 | -0.57664 | -0.5455 | about -0.5515 |
| QMBL periodic cells, J2 = 0: 108, 144, 300, 324, 576, 900, 1764 sites | -0.57664 | | -0.5514 to -0.5532 |
| QMBL periodic cells, J2 = 1/8: 64, 100, 108, 144, 196, 400 sites | -0.53498 | | -0.507 to -0.513 |

Started from [this Left to Solve problem](https://lefttosolve.com/physics/p/ground-state-energy-spin-half-triangular-heisenberg-antiferromagnet).
Submissions waiting there claim a lower limit of -0.5713995 (their pull request 334943), stronger than ours. We have not checked it.

## What is here

- `infinite-lattice/`: the program that proves both limits for the infinite lattice in one run (4.2 minutes, one core, 1.3 GB), with its argument. Its
  lower limit is -0.5788, from a cluster small enough for that site's memory limit.
- `lower/`: the stronger 19-site lower limits. `python prove.py hexagon19_J2_0.json` proves one from scratch in about 6 minutes with
  5 GB. `--cells-only` just checks which periodic cells it covers.
- `checks/`: second programs. They rebuild the cluster operator, the plain strip energy and the gate circuit (on a 24-spin state vector)
  with separate code. `eigenvalue19.py` rebuilds both 19-site operators and finds their lowest eigenvalues by Lanczos: -0.576627 and -0.534969.
- `search/`: how the weights, couplings and gates were found. Nothing here is needed for a proof. The scripts expect to be run from one folder.

## The lower limit in short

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
2. Entangle neighbouring strips with small gates across the seams. This layout comes from submissions 296385, 318511 and 334943
   on that site.
3. Let the strip know about the gates. Fit the derivative of the total energy with two- and three-spin edge terms, and take the ground
   state of the strip with those terms. At 6 rows and
   bond dimension 32 the three-spin terms lower the energy from -0.54018 to -0.54108.

Step 3 gives a short list of couplings instead of a large tensor file, so wider strips fit.

## What did not help

- Tuning gates and strip in turn with two-spin edge terms only: it stalls at -0.54414 for 6 rows.
- A 12-site triangle without corners and a 3 x 4 patch are no better than 10 to 14 compact sites suggest. Compact shapes win.
- Matrix-product states for QMBL's open 14x14 cell: at 14 rows and bond dimension 256 the plain strip is still about 0.02 per site above its
  limit, so this looks out of reach on our machine. We did not run the cell itself.
