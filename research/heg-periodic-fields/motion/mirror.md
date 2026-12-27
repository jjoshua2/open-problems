# Mirror the 128/31 transfer update

Post-hoc mechanism check for X-heg-cross-motion. The [matched panel](data/panelR0R1.md) found that the full [transferred increment](transfer_motion.md) increased the estimated energy in both phases on all seven targets. A step can cost energy because it points uphill or because it is too large. Measure the sign-reversed and quarter steps on exactly the same configurations. Keep both the original and bounded translation estimators.

## Replay

From `research/heg-periodic-fields/` with the original transfer models, R0/R1 banks, shift banks, native libraries and eight `motion/data/transfer{N}r{r}R0R1.json` files present, run

~~~bash
source motion/env.sh
nice -n 18 python3 motion/mirror.py all
~~~

[mirror.py](mirror.py) does two basis evaluations per chain, as in [transfer_motion.py](transfer_motion.py). Estimate 28–35 minutes on four CPU threads, about 1 GiB RAM and under 10 MiB of new files. No new sampling or training. Split the command into `freeze` then `score` instead of `all` to pause between stages. To try one cache first use `freeze --cell 64 30`. Run `all` afterwards.

* Complete cell and stage caches in `work/motion/mirror{N}r{r}R{0,1}.json` permit resumption with the same command. Keep the same working tree, libraries and archives. Caches check source, density library and transfer report hashes. The model manifests are rechecked. Resuming skips the underlying bank reads for cached cells.
* `motion/data/mirrorFrozenR0.json` stores the R0 predictions. `motion/data/mirrorR0R1.json` records its digest, cache digests, conditional energy comparisons, prediction errors and diagnostics. Existing summaries must agree byte for byte. Preserve any earlier files in a separate directory before an intentional independent replay.
* At cache creation the driver checks the original Refit metadata, training disjointness, model hashes, seeds, chain coordinate digests, pointwise product rule and translated probes for D and Transfer. For both shift procedures it compares D and Transfer chain numerator and denominator sums, their energies, their paired gain, chain errors, time and start splits and every common block SE with the archived transfer analysis. `maxTransferError` covers estimates and chain errors. Pooling checks distinct sampling streams and coordinate paths across jobs.
* The common R0/R1 reports already existed. The R0 pass reads the transfer report for each cell but compares only its R0 rows. All cells' R0 predictions are fixed before scoring the new R1 quarter-step contrasts. This split tests prediction on independent draws within a post-hoc analysis. The original full-step R1 results motivated the exercise.

## Signed path and the mirror

In each size, density and phase let $R$ be the local Refit state used for sampling. Let $A=(w_D-w_R)^T O(X)$ and $u=(w_{\rm Transfer}-w_D)^T O(X)$ be changes in the log envelope, with $O$ the translation-invariant Fourier basis. Thus $u$ already includes density scaling and any approximate 64-mesh compression. The [frozen law](transfer_motion.md) fixes its sign and normalization. At the 128/31 source Transfer reproduces Refit. The other seven cells are the transfer targets.

For $F_t=R\,e^{A+tu}$ the nodes are fixed. With the original signed projection weight $W$ and endpoint-averaged Refit local energy $E_R$, the [smooth-factor identity](../guide31/method.md) gives

$$
E(t)=\frac{\langle W e^{2(A+tu)}(h+t\ell+t^2q)\rangle}
           {\langle W e^{2(A+tu)}\rangle},
\quad
h=E_R+K|\nabla A|^2,\quad
\ell=2K\nabla A\cdot\nabla u,\quad q=K|\nabla u|^2.
$$

Use scaled coordinates $X$ in units of $r_s$ bohr and $K=10^6/(2Nr_s^2)$ for energies in µHa/e. The expectation is over the actual Refit draws and translation procedure. Both projection endpoints see identical $A,u$ and gradients. For the direct polarized fluid $W=1$. The code stabilizes each exponential with one maximum across the whole job and retains all draws. The integrand gives an integrated energy estimator.

`D`, `Transfer`, `Minus`, `Quarter` correspond to $t=0,1,-1,1/4$. Positive `TransferGain`, `minusGain`, `quarterGain` mean energy saved relative to D. The mirror measures **energy costs**

$$
o=\frac{E(1)-E(-1)}2,\qquad
c=\frac{E(1)+E(-1)}2-E(0).
$$

`odd` is $o$ and `even` is $c$. The exact full-step gain is $-o-c$ and the reversed gain is $o-c$. A positive $o$ favors reversal. If $c>|o|$ both full steps cost energy. Opposite signs probe directional response within this one family. Neither the finite odd term nor the finite even term isolates a local derivative unless higher orders are negligible.

## R0 prediction of R1

Write $[f]$ for the normalized signed mean with weight $W e^{2A}$. With $x=2(u-\mathrm{const})$, expand the ratio at zero as $E(t)=E(0)+at+bt^2+O(t^3)$. Matching numerator and denominator coefficients yields

$$
a=[\ell+x(h-[h])],\qquad
b=[q+x\ell+\tfrac12 x^2(h-[h])]-[x]a .
$$

`slope` is $a$, `quadratic` is $b=E''(0)/2$, and `metric` is the kinetic term $[q]$. The remaining terms in $b$ include the change in the sampling weights. Additive shifts in $h$ and $u$ cancel in these derivatives. The code recenters both for numerical stability.

Freeze two R0 predictions for the same quarter-step saving. `taylorGain` is $-a/4-b/16$. `mirrorGain` is $-o/4-c/16$ from the R0 finite mirror. The latter measures how much a quadratic through the full steps predicts. `R1quarterGain` uses only the independently sampled R1 ratio contrast. `R1minusTaylorGain` and `R1minusMirrorGain` subtract the respective R0 prediction, adding independent stage variances. No multiplier or direction was selected using these tests. Report adverse predictions and errors too.

## Reading the summary

In `cells`, each cell has `primary` and `bounded` entries for G and C. They share the direct fluid result. Both crystal estimators reuse pinned draws. Do not count these as independent repeats. The four energies, three gains, `odd` and `even` average both stages and twists equally. The forecasts, derivatives and metric use R0 only. `targets` reports separate 64, 128 and seven-target equal-cell means, excluding 128/31 from all three. Counts of positive central values are descriptive.

[stats31.py](../guide31/stats31.py) jointly deletes each chain from all signed ratios in a contrast. For the nonlinear derivatives, the driver recomputes the ratio expansion in every deletion and split. Fixed-block and lag errors use the first-order influence of the same ratio expansion. `value` is the estimate and chain SE. The maximum block error is taken after combining matching block sizes. Errors condition on the common trained source and target models. The raw cache retains per-job weights, amplitude overlap, lag estimates, influence tails, split diagnostics and block errors. The summary gives the worst weight statistics over the four path points and participating jobs.

**Conventional 64/30 R1 crystal twist 11 failed overlap** in the direct panel. Keep this warning on affected contrasts and means even when a paired error is small. The bounded sensitivity covers every cell. Signed reweighting cannot establish equilibration or kinetic balance from these data. Compare the direct [panel diagnostics](data/panelR0R1.md) and confirm any promising step with fresh direct chains before treating it as an improvement.
