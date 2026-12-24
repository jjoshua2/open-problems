# Charge and distant bond order on the polarized grid

Use the final held-out `gasP` and `polar` banks at each matching size, density and **final** twist. Keep 10 and 11 separate. Both states have one spin species, so the longitudinal spin structure factor with labels +1 equals the charge structure factor. There is no independent spin-order test in these banks.

From `research/heg-periodic-fields/`, with NumPy and the existing day sample files, run

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
nice -n 18 python3 grid/order.py --selftest
# Example with earlier 128/32 twist-10 controls, if their banks are present
nice -n 18 python3 grid/order.py gasPB10 testP10 > work/day/grid-order-example.json
```

`from grid.order import measure` provides `measure(key, draws=128)` from the research root. It reads `day/data/KEY.json` and `work/day/KEY.npz` and returns a JSON-compatible dictionary. The default takes 128 equally spaced indices per chain, or the entire chain when shorter. Use independent banks to confirm selected contrasts. Compare `estimate` entries, each [value, delete-one-chain standard error]. The clock and peak memory for reading a bank depend on the original uncompressed chain length. The code loads one coordinate array of 16 × chains × stored draws × N bytes plus small blocks for analysis. There is no determinant evaluation or fit.

## Charge

Positions use units of the density radius. Directions use the two rows of the reciprocal primitive lattice G. Each value is the weighted average of the squared modulus of the mean particle phase, S(q)/N. Multiply by N for conventional S(q). The spinless fluid uses unit weights. The crystal uses the signed translation weights in column zero of `rows`. Every observable depends only on relative coordinates or Fourier magnitudes, so shifting the entire configuration between projection endpoints leaves it unchanged.

- `minimum` averages the shortest reciprocal cell vectors, retaining one of each ± pair. This shell changes with size and has different degeneracy in the two tori.
- `quarter`, `half` and `offAxis` are G₂/4, G₁/2 and G₁/2 + G₂/4. Their physical wavevectors match across sizes at equal density. Across densities they keep q times the density radius fixed.
- `Bragg` averages G₁, G₂ and G₁ + G₂. `Bragg0` through `Bragg2` show each contribution. `background` averages other modes in 3.55 ≤ |q| r_s < 4.05. A rising Bragg contrast against that shell helps distinguish a peak from a broad liquid maximum. A rotated lattice may move peaks outside the chosen star.
- At fixed physical q, short-range correlations normally give S(q)/N of order 1/N. A nonzero value on two finite cells does not establish a thermodynamic limit. Check the individual modes and the twist sensitivity.

## Distant angular correlations

For each electron i, average exp(i m θᵢⱼ) over every other electron strictly closer than 2.4 r_s. Call the result Aᵢ. Empty neighborhoods contribute zero. The `neighbors` and `isolated` outputs track coordination and the empty fraction. The cutoff contains the ideal triangular nearest shell and excludes its second shell. The sixfold harmonic m = 6 tests triangular orientation. The fourfold harmonic m = 4 controls for a different angular symmetry. Its magnitude need not vanish for a fluid in a finite cell. `local6` averages |Aᵢ|². `global6` averages |Σᵢ Aᵢ/N|² and includes self and shared-neighbor contributions.

For the distant statistic both centers are at least 4.8 r_s apart. Their open neighborhoods cannot share an electron by the triangle inequality on the periodic torus. The upper edge of every bin is less than half the shortest cell height. In that circle the displacement has fractional components strictly between −½ and ½. Rounding the fractional coordinates therefore identifies every selected image even in the skew cell. Distances outside that circle are never used as radial measurements. Both sizes have the bins [4.8, 5.6) and [5.6, 6.4). Only 128 adds [6.4, 7.8) and [7.8, 9.2). Compare matched bins first.

For one radial bin, sum over unordered center pairs and all retained draws in each chain c. Each pair has the signed configuration weight w. Define

- D_c = Σ w, the signed pair count
- P_c = Σ w Re(Aᵢ Aⱼ*), the angular product
- M_c = Σ w (Aᵢ + Aⱼ)/2, the marginal using the same center selection

The `r5.6_6.4` entries, for example, give

```text
pairs      = Σ D_c / Σ_draws w
raw6       = Σ P_c / Σ D_c
axis6      = (|Σ M_c|² − Σ |M_c|²) / ((Σ D_c)² − Σ D_c²)
connected6 = raw6 − axis6
```

The axis term uses only **distinct chains** in both products, eliminating within-chain self-products. It estimates the squared conditional mean due to a preferred axis, including a direction pinned by the finite cell, trial state or occupation shell. The ratio can fluctuate below zero. Do not clip it. Ratios of random sums retain finite-sample bias. A completely pinned ideal triangular lattice has raw6 = axis6 = 1 and connected6 = 0. A coherent orientation wandering between configurations can leave a positive connected signal. A frozen mixture of orientations across chains can mimic it. Compare the start and time splits and repeat on fresh chains. These statistics build on the [earlier distant sixfold control](../exchange/six.py) with a fixed finite support and explicit distance bins.

## Checks and limits

The self-test checks triangular-lattice charge and bond values, wraps, common translation, permutation, explicit image enumeration in both cells, and the distinct-chain denominator with signed synthetic weights. It compares against a constant axis and a set of different directors. For a bank-level comparison, use the earlier `day/data/order_KEY.json` values for minimumCharge, fixedCharge, stripeCharge, BraggCharge and offAxisCharge when available. Their draw indices match the default on banks with at least 128 draws per chain.

`weightESS` is the signed weight fraction, not an autocorrelation estimate. Inspect `negative`, `maxRelativeWeight`, `minLeaveOneMass`, and the bank-level move and kinetic diagnostics. Ratios with nonpositive full or delete-one signed masses raise an error. A split with a nonpositive mass is flagged. `splits.time` reports early minus late halves. `splits.starts` pairs adjacent even and odd chains, reporting even minus odd when there are at least three pairs. These are mixing screens. A quiet split does not demonstrate equilibration.

A candidate fluid with orientational order should retain an angular signal at increasing distance across independent ensembles and twists while lacking crystal-like Bragg scaling. Look at raw and connected signals together, since a cell-pinned crystal can have a vanishing connected statistic. The radial bins and harmonics are correlated. Differences among them require a joint jackknife or an independent repeat. The two cell sizes, different geometries and constrained trial families alone cannot identify a distinct phase, locate melting, or determine a decay exponent.
