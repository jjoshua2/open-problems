# Checkpoint (Hubbard, 2026-12-31 ~21:45 ET) — X-tV-P16-charge-hull-other-V

Work in progress, no certificate claimed yet.

- `tvbasis.py`: signed translation momentum blocks of periodic 4x4 spinless t-V, exact Gaussian integers, unnormalised orbit basis (orthogonal, integer norms). Dimension checks: sum of block dims = C(16,N) for N=0..8; N2 block dims 6/8 and N3 dims 35 match the V=10 complete-hull record.
- Float block spectra reproduce known values: V=10 E2 -5.531514757, E3 -6.052126838, E4 -6.024374479, E5 -4.052055274, E6 -1.815449248, E8 -1.057894060; N5 V=1 -10.240650492, V=0.1 -11.802611098.
- `tvcert.py`: exact Rayleigh upper bound from a dyadic-rounded eigenvector proposal, exact LDL lower bound by bisection, directed hull. V=10 control (`v10.log`) reached N=0..3 with intervals consistent with the recorded V=10 values, but the Fraction LDL is slow (N=3 86 s) and was stopped during N=4.
- `bareiss.py`: fraction-free Gaussian-integer Bareiss PD test, about 6x faster than Fraction LDL; still being timed on N=8 blocks.

## Update ~22:30 ET
- Exact Fraction LDL / integer Bareiss were too slow for N>=6 blocks (Bareiss 197 s for one N=6 block of dim 490).
- `verpd_fast.py`: Rump-type PD certificate, ||I - G* A G||_F < 1, evaluated in float64 with a proven rounding-error bound (gamma bounds, outward rounding). Agrees with the exact Fraction check on N=3 and N=4 blocks, including shifts 1e-9 below the lowest eigenvalue. Not-PD is certified exactly by a dyadic vector with nonpositive quadratic form (`verpd.py`).
- V=10 control rerun (`v10.log`): N=0..6 intervals contain the recorded V=10 values (E2, E3, E4, E5, E6). N=6 took 452 s.
- Hull decision rewritten so a 'ground' verdict requires a nonempty open mu interval certified by directed bounds.

## Update 22:45 ET
- V=10 control reached N=7: [-1.316451443000, -1.316451384579]. N=8 running. Fixes: shift scaling uses the exact rational denominator; blocks certified above the sector are tested at the Rayleigh upper rounded up to 1e-9.

## Update 23:05 ET
- V=10 control finished (2304 s wall). Rigorous hull (rehull.py) gives ground sequence 0,1,2,3,4,8,12,13,14,15,16, matching the recorded complete diagram; transition enclosures contain the recorded ones. N=5,6,7 excluded above the N4/N8 chord by 0.7307, 1.7257, 0.9831 t.
- V=1 run started; V=0.1 and V=0.01 chained after it, one at a time. Per-sector partial JSON added.
