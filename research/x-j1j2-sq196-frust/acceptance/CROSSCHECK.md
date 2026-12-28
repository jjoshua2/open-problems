# Independent sampler check

The two fixed mixed runs are complete. Preserve the estimate from PLAN.md.
Seeds 22, 33 and 44 form the timing panel. Report every run. Repeat the
33 mixed panel with the slower unfused evaluator, including identical
initialization, and compare trajectories and CPU cost.

Run one additional untouched seed 94567 with 100% direct acceptance and
the same state, starts, burn and number of measurements as one mixed
holdout. Report all gates and compare to the frozen mixed estimate using
the two independent chain errors in quadrature. A discrepancy greater
than 2.5 SE, a persistent trap, or a failed pooled tail gate merits
investigation. This check is separate, with no selection or pooling
into the mixed estimate.

```sh
python acceptance/run.py runs/two_0.6_bc11.npz out/reference-33.npz 33 .05 \
  --steps 96 --burn 80 --scale .8 --quadratic .64 --reference
python acceptance/run.py runs/two_0.6_bc11.npz out/direct-94567.npz 94567 1 \
  --scale .8 --quadratic .64 --burn 80 --chains 64 --steps 384
```
