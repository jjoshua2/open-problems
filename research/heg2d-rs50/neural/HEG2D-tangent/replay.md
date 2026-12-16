# Reproducing the calculations

Keep the sibling packages on this branch. From this directory run

~~~bash
bash replay.sh
~~~

Requires Python 3.12, NumPy, SciPy, JAX on CPU and g++. The working environment used NumPy 2.3.5, SciPy 1.17.0, JAX and jaxlib 0.6.2, Numba 0.68.1. The script checks hashes and builds the radial library locally. It recomputes all eight source and target comparisons, the retrospective matched comparisons, and the four direct 30 cases plus the flagged-case repeat from saved arm arrays. It checks degree identities with rational arithmetic, central derivatives on subsets at 15, frozen slopes against the earlier numerical results, all saved compression maxima, flags and saved contact errors. It does not redraw chains or regenerate all exploratory scans.

For a full rebuild in a **disposable** checkout, run one of

~~~bash
bash regenerate.sh
bash regenerate.sh --sample
~~~

The first starts from stored raw rows. The second also redraws the 13 new batches. Both use the preexisting [mixed study](../HEG2D-mixed) and earlier checkpoints. The scripts replace outputs. Hashes describe the committed files only. Tiny floating point differences can change trajectories. Compare regenerated estimates and uncertainties, not the bytes of a stochastic rebuild. Models derive from the [earlier provenance](../HEG2D-mixed/REPLAY.md), including the Apache-2.0 patunz checkpoints. The extra 37 and 42 anchors use the corresponding 10 and 20 plain models from HEG2D-repair. The suffix _close denotes the new minimal-carrier samples at 30. In particular use models/26_P_13_13_30_close/params.npz for the minimal trial, not the original transfer at the same density.

## Raw evidence

- draws holds 8 independent batches. repeat holds four direct 30 batches. follow contains the separate 42/30 follow-up. These 13 × 24 × 80 = 24,960 retained configurations are correlated. New draws used roughly 7–8 aggregate CPU minutes including sampler compilation, plus analysis, checks and replay. No GPU or parameter optimization.
- Each raw array stores energy in µHa per electron, potential in Ha per electron, fractional positions and the fractional log gradient. The 8-arm arrays in forecasts, observations, via23, matched and the two direct test folders use axes arm, chain, time, then log weight and energy. Order is unchanged base, 00,10,01,11, reciprocal, 11 with radial fix, reciprocal with radial fix. No values from the subsequent smooth-eta experiment enter them. The code generates large intermediate exploratory arrays in the ignored cache directory.
- The four spectral corners are d,b = 1/2 or 1. Use the same six-scale displacement, eight Euler steps per unit duration, spectral coefficients (5/3,1,−.75,4) and reciprocal coefficients (p,1/p,0,0) with p=1+rs/20 as in [the earlier study](../HEG2D-mixed/THEORY.md). Bare Coulomb Ewald energy per electron and physical kinetic energy are evaluated in the same square Gamma convention throughout.
- Each run has 24 independent starts, alternating uniform and compressed by 0.14. No restarts. The [sampler](../HEG2D-expansion/sample.py) tunes during 2,400 warmup moves, retains 80 positions every 32 moves and proposes opposite-spin exchanges every fourth move when applicable. Require relative weight ESS ≥.15, max chain mass ≤.25, moving chains and negative full-density compression maxima. Weight ESS does not account for temporal correlation. Flag rank/folded split R-hat above 1.05 and start or time differences above three combined SE. Time split SE is diagnostic since halves may be correlated.
- Errors on paired changes use the larger of influence-block SE through whole chains and delete-one-chain jackknife. Recompute normalizations per split. Use quadrature for independent comparisons. Derivatives and first-order overlap estimates use chain jackknife. Reused source draws and shared controls make differences correlated. No correction for selection, missing modes or residual equilibration bias.
- [Eight source comparisons](audit.json) include low Fourier mode R-hat, minimum movement, time and start splits, chain deletion ranges, influence R-hat and signed standardized residuals. Only the 26/35 via23 reciprocal arms fall below threshold in the chosen forecasts. Both direct 15→35 attempts are archived separately and rejected. The 30 [confirmation](repeat.json) and [follow-up](follow.json) include the same checks. Their worst arrays are minimum relative ESS, maximum chain mass, maximum contrast or absolute R-hat and maximum split discrepancy. On the 13 directly sampled batches, weight ESS ≥.347, max chain mass <.070. The first 42/30 batch failed the split check and remains flagged.
- [Compression](pressure.json), [confirmation](repeat_pressure.json), [follow-up](follow_pressure.json), [controls](extra_pressure.json) and [node patch](smooth_pressure.json) scan eight probes with 15 contractions through 0.04, full log squared amplitude, log determinant of the coordinate map and the volume factor 2N log c. No maximum was positive. This finite screen cannot certify global stability. No uncapped internal square was used. All map steps tested require positive determinant. [Cartesian checks](verification.json) on four cells used JAX Hessians on four points apiece for baseline energies and checked the physical reciprocal-plus-radial log amplitude, exchange, translation and one gradient per cell. Maximum baseline energy discrepancy was below 4e−10 µHa/e. See [verify_state.py](verify_state.py) for the executable state and tests.
