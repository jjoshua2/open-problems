# Transfer of optimized continuum polynomial without refitting
The rational coefficients (1, 613/400, 6317/5000, 379/125, 4) were
chosen only for square H4 with spacing 2.4, smear radius a=2, ball kernel.
Transfer precisely the same profile to all four previously-unseen QMBL
rectangular proton arrangements (side y=2.4, x=1.8, 2.188, 2.646, 3.0).
Both independent 3D interval norm enclosures passed with conservative
common floors. All four beat the preceding simple beta/profile lower
bounds. This is generalization of a mathematical certificate, not
evidence of a learned exact electronic state.

Reproduce with OPENBLAS_NUM_THREADS=1 python transfer_poly.py.
The square coefficients are read from poly_tight_2.4_2.4_2_ball.json;
geometry/source metadata pinned. Individual optimization might improve
these further; no coefficients were changed on the transfer run.

Negative screens: in the dense square R1, a=2 and a=2.5 gave worse
certificates than a=1.5. Numerical minimax fitting against a finite
set of four-electron configurations (fit_pairs.py) proposed a new
profile but both continuum interval checks were weaker at accessible
refinement; no score registered. No claim of globally strongest bound.
