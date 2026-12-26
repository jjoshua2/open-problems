# Prospective check on H102 before evaluating the larger states

The eight [historical jobs](precursors.csv) include two low-cost same-operator energies at D=60 and 120 and the maximum discarded weights w at both. Test an effective exponent p = log₂(w₆₀/w₁₂₀). For energy per atom e, set

$$
C(D) = [e(60)-e(120)]\,(60/D)^p/(1-2^{-p}).
$$

The predicted gain going from D to D′ is C(D) − C(D′). This assumes a power law over a limited budget interval and proportionality between energy error and maximum discarded weight. It cancels a common additive operator error. Do not use a mixed-operator energy difference as input. The powers are effective, with sweeps and convergence mixed into them.

The historical comparison is retrospective. Predicting compression from the largest tight run to the compact run gives mean absolute error 0.256 µHa/atom and maximum 0.734 over eight archived jobs. Fixed exponents 3 and 4 give MAE 0.387 and 0.651. Compression uses KeepOne, so the effective dimensions may differ.

For 102 atoms at 1 bohr fit only the old 60 and 120 runs. Reference the old 121 tight result of −34.773541498 Ha total. The exponent is 2.997577. Predictions in µHa/atom are +1.537 for 132, +2.721 for 144, +3.797 for 160, +4.659 for 180 and +5.210 for 200. Test the largest completed larger state and report every tight evaluation. Count a prediction as useful within 1 µHa/atom. Compare the energy of the saved tensors using the tight operator. Keep incompletely optimized runs separate. No inference of exact energy or official score.

The new run has finished its D40 stage. No new D≥121 measurement has been made at this point. Run `python forecast.py` from this directory.
