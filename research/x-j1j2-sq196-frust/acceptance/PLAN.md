# Frozen square 196 test, 2026-12-28

Use the two checkpoint at J2 = 0.6. Use the signed polynomial with linear multiplier 0.80 and quadratic multiplier 0.64, the square of the linear multiplier. This scales one- and two-step contributions as powers of a common step. It avoids the host-ratio-dependent suppression of the second-order term in the archived driver. This is a state change, separate from the sampling change.

Pilot seeds 11 and 22 are excluded from the decision. Use 5% direct full-ratio moves chosen independently on each opposite-spin proposal and 95% staged moves, with unchanged proposal law. Two fresh seeds 57013 and 81233, each with 64 chains (first half stored, remainder random), fixed host preparation, 80 dressed burn sweeps, 384 draws every two sweeps. Include every draw, even if diagnostic gates fail.

Compare with −0.476780 per site. On each seed require >3 independent-chain SE, both pooled Hill fits ≥2, variance/N <0.01, no persistent severe excursion, stored vs random means within 3 combined chain SE. Check between-seed agreement within 2.5 combined SE. Report group fits and split-half consistency separately. Record low Hill estimates even in subgroups. This tests a research candidate only.

Run from the parent directory with OMP_NUM_THREADS=8, single BLAS threads and the compiled library.

```sh
for seed in 57013 81233
do
  python acceptance/run.py runs/two_0.6_bc11.npz out/hold-$seed.npz "$seed" .05 \
    --scale .8 --quadratic .64 --burn 80 --chains 64 --steps 384
done
```
