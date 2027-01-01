# Checkpoint (Hubbard, 2026-12-31 ~21:45 ET) — X-tV-P16-charge-hull-other-V

Work in progress, no certificate claimed yet.

- `tvbasis.py`: signed translation momentum blocks of periodic 4x4 spinless t-V, exact Gaussian integers, unnormalised orbit basis (orthogonal, integer norms). Dimension checks: sum of block dims = C(16,N) for N=0..8; N2 block dims 6/8 and N3 dims 35 match the V=10 complete-hull record.
- Float block spectra reproduce known values: V=10 E2 -5.531514757, E3 -6.052126838, E4 -6.024374479, E5 -4.052055274, E6 -1.815449248, E8 -1.057894060; N5 V=1 -10.240650492, V=0.1 -11.802611098.
- `tvcert.py`: exact Rayleigh upper bound from a dyadic-rounded eigenvector proposal, exact LDL lower bound by bisection, directed hull. V=10 control (`v10.log`) reached N=0..3 with intervals consistent with the recorded V=10 values, but the Fraction LDL is slow (N=3 86 s) and was stopped during N=4.
- `bareiss.py`: fraction-free Gaussian-integer Bareiss PD test, about 6x faster than Fraction LDL; still being timed on N=8 blocks.
