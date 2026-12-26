# Frozen single-position transfer

26 December 2026. The pooled inverse-response multiplier gave small improvements on the direct samples for the eight-position 6×16 and the three-position 6×32 states. A cheaper test is to keep just the one position used by #287. Transfer the two pooled coefficients unchanged. No refit on the new data.

Use 48 chains, seed 42359, 256 discarded sweeps per chain, then 96 saved rows per chain with three sweeps between draws. Correct the nonlinear numerator using one allowed hop on one randomly selected parent per two saved rows. Use the same jackknife over chains. Report the paired gain and unsigned sensitivity on #287. An improvement by at least three paired SE merits testing. Also report the original .06 bounded step as a positive control and the unadjusted absolute energy as a sampling check. No score or record claim.
