# Optimized radial supersolution
Instead of a single beta radial perturbation, set g'(r)=h(t) P(s),
t=r/a, s=t/2 in [0,1], P a polynomial in Bernstein form with positive
coefficients and c0=1. Outside compact support g'=0. The cusp is exact.
The local upper Q is
  Q = |sum h(t)P(s) u_A|^2/2
      + sum [ -d(hP)/ds /2 + (h-hP)/s ]/(2a).
The second bracket is itself an exact polynomial, since P(0)=1. This is
equivalent to the derivative-based expression in README.md. Numerical
minimax optimization proposes rational coefficients only. No screen or
optimization tolerance enters the proof. The result is certified over a
cover of the whole coordinate octant by interval evaluation.

poly_tight.py converts both polynomials to exact rational Bernstein
coefficients. Restrict them to each interval by two de Casteljau
subdivisions and use the convex hull of the new control points.
poly_tight_alt.py independently encloses the vector norm by a center
representative and angular deviation. check_polys.py verifies 6600 exact
rational values and interval containment tests. The original, more
pessimistic direct expression is poly_barta.py.

At square spacing 1, a=3/2, optimized rational coefficients give
primary -1.995727 and alternate -2.172686 Ha/e, versus prior -2.977829.
At square spacing 2.4, a=3/2, primary -1.303406, alternate -1.325323,
versus former -1.413673. Use weaker common floor until further proof.
These are continuum lower bounds only; the variational energies are
not rigorous lower comparators.
