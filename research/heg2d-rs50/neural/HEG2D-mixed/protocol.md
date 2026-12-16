# Forward test of the short rectangle

All 14 earlier plain cells informed development. Use the unmodified old spectral shape,
d,b in {0.5,1}, and the four savings in the order M, A, I, M+A+I of
[forecast.py](forecast.py). Primary prediction is the spin model in
[predictions.json](predictions.json), including rounded I. Test absolute residuals,
sign and loss versus always short and always long. Also compare the other forecasts
as recorded, including a crossover between powers 1 and 1.5.
No fit or pilot on the new energies for these predictions.

Three square Gamma SJB checkpoints are from patunz/qmbl-heg2d commit
7ea9812f993ef36a26f9329a588ad6525f91a86e, checkpoints/square_<key>.npz,
Apache 2.0. They were fitted per system. The source has no 15. Use the arithmetic
mean of the equivalent fractional coefficients at 10 and 20, preserving the linear
cusp constraint. Treat 15 as artificial baselines. No extended positive term.

For each case in targets order (index i from 0) use the expansion sample.draw routine,
seed 913000+100*i, initial RNG seed+77, 24 chains alternating uniform and contracted
by 0.14. Warm up 2400, then 80 draws at stride 32. Use all chains for fixed predictions,
first and second 12 separately for pilot and evaluation. Keep paired SE as max of
influence blocks and chain jackknife. Report split checks, actual acceptances, low-mode
power and compression ratios including volume and Jacobian. Reject a trial on a positive
stress maximum, weight ESS below .15, peak chain over .25 or a stuck chain.
Flag split rank/folded R-hat above 1.05 on starting energy or paired influence,
or a start-group gap over three paired-estimator SEs in quadrature. Do not discard
failed results. A second seed if needed is separate. No official scoring.
