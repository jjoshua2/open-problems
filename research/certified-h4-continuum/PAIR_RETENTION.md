# Retain complete residual pair repulsion in molecular lower bound

After the smeared Coulomb completion, we dropped the nonnegative residual
pair interactions w(r)=h(r/a)/r. For the positive product supersolution,
the exact many-particle quadratic-form lower is
  E >= C + inf_{x1,...,x4} [ -sum Q(x_i) + sum_{i<j} w(|x_i-x_j|) ].
This is true even without fermionic antisymmetry and no assumption about
the actual electron density or pair distribution.

Partition the whole support into dyadic cubes of side 1/4 bohr, recursively
refine subcubes and retain the maximum Q upper bound per root cube.
Use the reflection symmetries to duplicate bounds onto the full 3D box.
Low-Q cubes and the entire exterior may be grouped as a dummy position
with Q upper at least their maximum and zero pair lower. For any pair of
ordinary cubes, the maximum possible distance is the square root of the
sum of the three squared coordinate extrema. Since w decreases, its value
at that maximum is a rigorous lower bound. Include all six pairs, including
two particles choosing the same cube. Quantize Q upward and W downward to
integer microhartrees (guard against rounding); all combinatorial costs
are then exact integers.

discrete_min.cpp checks every sorted 4-multiset, pruning only via
nonnegative omitted pair terms and ordered Q maxima. pair_poly.py also
runs an independent exact integer minimizer, fixing the first pair and
vectorizing the remaining two positions, including their mutual repulsion.
Both must return identical minima. Alternate norm enclosure is selected
with ALT_NORM=1. The proof is finite, not Monte Carlo, and doesn't assume
a finite electron orbital basis.

For square spacing 1, a=3/2, degree-four optimized polynomial, level 5,
threshold gap 0.15: primary lower -1.878664, alternate -1.948999 Ha/e.
The alternative calculation without retaining any pair repulsion would
give -2.0109354, so retaining all six pairs independently improves the
lower by 0.061936 Ha/e on that same cell cover. The earlier common
continuum floor -2.172686 improves by 0.223687. Both integer minimizers
matched on each cover. This is not a ground-state solution and the true
energy is substantially higher. Reproduce:
  g++ -O3 -std=c++17 discrete_min.cpp -o discrete_min
  OPENBLAS_NUM_THREADS=1 python pair_poly.py 1 1 3/2 ball .15 5
  ALT_NORM=1 OPENBLAS_NUM_THREADS=1 python pair_poly.py 1 1 3/2 ball .15 5
The optimized polynomial coefficients are pinned in poly_1_1_3-2_ball.json.
