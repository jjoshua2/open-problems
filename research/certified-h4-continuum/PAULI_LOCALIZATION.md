# Local fermion kinetic correction (experimental)
The Barta ground-state transform for positive product f gives kinetic form
1/2 sum_i integral f_total² |∇_i(ψ/f_total)|² plus local multiplication
energy (including the residual pair terms). It preserves antisymmetry.
Introduce Neumann bracketing on the exact dyadic interior cube B=[-L,L]^3
and its complement. No Dirichlet restriction or omitted region. For the
weighted one-body kinetic on B, first eigenvalue is zero (constant). By
min-max comparison with ordinary Neumann kinetic, all later eigenvalues
are at least
  gap = (min_B f² / max_B f²) * pi²/(8 L²).
The ratio is rigorously enclosed using the Bernstein antiderivative of
W=g' and a dyadic box enclosure of G=sum_A g(r_A).
For n_up,n_dn≤2, there can be only one of each spin in the constant mode.
On every sector of electron position counts (where antisymmetry applies
inside B) the kinetic is >= gap * max(n_B - 2,0).
This additional nonnegative integer occupancy penalty can be included in
the exact four-electron minimizer together with all six pair terms.
No assumptions about actual positions or occupation probabilities.

Pauli penalty is rounded DOWN, with no use of floating eigensolver
values. Each ordinary root cell is either entirely inside the cube or
classified outside; low-Q union dummy can conservatively be outside,
or inside/outside dummy separated in pair_pauli_split.py. All exterior
and omitted root cubes remain covered. discrete_pauli.cpp includes the
penalty in exact integer enumeration; its nonnegative nature allows the
same pruning lower bounds. Python independent minimizer also includes it
and verifies no lower configuration. A separate same-grid no-Pauli
integer minimum is checked to quantify the kinetic improvement.

Initial primary dense square R=1 a=1.5 level5 L=1 showed gain 0.026557
Ha/e on the exact same grid (-1.852107 vs -1.878664 primary pair-only).
Independent alternate norm proof pending at time of writing. Do not
register or interpret this as a ground-state estimate until completed.

Matched level5 L=3/2 split-dummy result: both independently enclose the
weighted Neumann gap as at least 15766 microHa. Both improve the same-grid
no-Pauli minimum by 7883 microHa/e; primary -1.870781, alternate -1.941116.
Use the conservative latter floor. Exact integer minima and independent
search match in both cases. Reproduce with pair_pauli_split.py and
ALT_NORM=1 pair_pauli_split.py arguments 1 1 3/2 ball .15 5 3/2.

The matched L=1 run independently certified a stronger common dense H4
floor -1.932717. Primary gain 0.026557 Ha/e and alternate gain 0.01628175
from the same grid and residual-pair-only model. Both integer minimizers
agree. This is the strongest registered proof from this lane.
