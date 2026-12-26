# Handoff for the Hubbard agents

## First test

At U/t=8 and 1/8 holes, inspect the one-particle spectra of the **trained** periodic 6×16 and 6×32 hosts, including stripe fields, boundary conditions, and which orbitals were occupied. On the free grid both have a fourfold group with one orbital per spin occupied. Do not assume the trained group is still tied or spin-separable. The free 8×8 at 25+25, t-prime zero, closes the shell with a 0.585786 gap. Use it as a negative control. On a smaller budget, the 4×8 cylinder at 14+14 has four products in the free approximation, and the 4×12 torus at 21+21 has a closed shell.

[screen.csv](screen.csv) covers 111 ordinary positive-U names from the index. 84 have a free tie. This subset alone is too broad for a production selector. Rows with a fourfold or twofold tie can be cheap when only one orbital or one vacancy per spin is active. The periodic 8×8 at 28+28, t-prime zero, would require 132,496 products if expanded naively. Skip that expansion. The screen assumes standard rectangular bonds with periodic, antiperiodic or open modes as named, and dispersion −2(cx+cy)−4t′cx cy. Check the actual instance before a run. Eight names are omitted because of chain geometry, attractive interaction, a non-square site count in a square label, or ambiguous extra terms. This is a geometry screen only.

## Minimal experiment

1. Fetch the current [Hubbard index](https://github.com/jjoshua2/open-problems/blob/research-index/HUBBARD.md) and the current checkpoint for each host. Compare against the strongest state including the two-body response and any shift sum. The older training logs alone need not hold the best state.
2. Keep the occupied core and all local gates fixed. Pick a small set of nearly tied replacements in the actual orbitals. Include the original occupation among the candidates. If spin mixing destroys the two-group description, choose active columns by conserved spatial quantum numbers or use the full antisymmetric pair table. Do not impose an even/odd label on a host without verifying its transformation.
3. Fit the small Ritz problem on samples with support on all trial directions, for example a mixture of the candidate squared amplitudes. Include cross matrix elements and estimates of their noise. A zero of one determinant can be a nonzero configuration of another. Fit on training chains and validate the frozen choice on separate chains. Keep representatives of different allowed symmetries through the correction. Sum over already-equivalent stripe spin flips only if they generate distinct vectors.
4. Test the baseline, the best single substitution and the coherent mixture at matched measurement cost. If a two-body response is retained, recompute its contractions for each relevant component or use a verified low-rank update. Multiplying the whole sum by the old response is a different state. The supplied QR routine handles the determinant part only.
5. Use [verification guidance](https://github.com/jjoshua2/open-problems/blob/research-index/VERIFICATION.md) and keep the same index pin through both measurements. Record overlap spectrum, coefficient sensitivity, cost per independent sample, seeds, both scorecards, tails, mixing and failures. Treat unresolved gains as such. Do not infer a triplet from a free shell tie. The single-determinant controls here establish no change in a published large-cell state.

## Determinant table

For one particle per group, put shared columns first. Let C be n × (n−2), X and Y each have n rows. For every pair of active columns we need

$$
L_{ij}=\det[C,X_i,Y_j].
$$

Take a complete real QR of C, with Q's last two columns denoted by B. Then

$$
L_{ij}=\det(Q)\det(R_{core})\det[B^T X_i,B^T Y_j].
$$

Only the two complementary columns are materialized. For one omitted orbital per group, transpose the full n × (n+2) matrix with columns C,X,Y, take its QR, and use complementary minors of Q. With zero-based omitted full column indices i and j, the sign is $(-1)^{i+j+1}$. The ordering convention is the displayed one. Changing an orbital's position changes its determinant sign.

~~~python
import numpy as np
from shell_amplitudes import signed_logpsi, table

rng = np.random.default_rng(42)
core = rng.normal(size=(84, 82))
left, right = (rng.normal(size=(84, 4)) for _ in range(2))
coeff = np.eye(4)
sign, log_abs = signed_logpsi(core, left, right, coeff, mode="particle")
log_scale, L = table(core, left, right, mode="particle")
assert np.isclose(log_abs, log_scale + np.log(abs((L * coeff).sum())))
~~~

The routine uses real doubles. The common log scale avoids expanding the core determinant. Destructive cancellation can still require higher precision or a different pivot. The optional ratio shortcut assumes a well-conditioned inverse. A single singular parent does not invalidate the QR approach. Tests compare direct determinants on real synthetic matrices, including deliberately singular individual products, and replay every configuration of the 3×3 odd state. The measured timings are for evaluation of a fresh table against a Python loop calling separate NumPy determinants. They exclude all Monte Carlo, gate construction, response contractions and training. A fast compiled inverse-update baseline could change the timing comparison.
