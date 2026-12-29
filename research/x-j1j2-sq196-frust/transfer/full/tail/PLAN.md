# Shuriken tail stability protocol

Follow-up to the [two full research scores](../guided). The first score had Hill index 2.009. Freeze the same [signed state](../96/state.dat) and [research runtime](https://github.com/jjoshua2/verifier/tree/dc15781097e4064f267f1f139cef1135e576586b). The only new runtime behavior requested here is a passive trace. No change to the science gates or sampling.

Run both plain-exchange diagnostic arms in order, independently initialized. Use the frozen C host, 9 OpenMP threads, NetKet 3.23, the checked compact estimator and 64 chains × 4,096 production steps per chain, 262,144 draws each, four-hour cap per arm. Save all warnings and draws. No early selection, rerolls or clipping. The lower chain count makes these screens. They do not replace or combine with the existing scores. If technically interrupted replay the identical protocol and disclose the cause.

| Arm | Seed | Burn sweeps | Production |
|---|---:|---|---|
| ordinary | 319628073 | 4,096 ordinary | ordinary |
| guided | 319628107 | 4,096 guided + 16 ordinary | ordinary |

Report actual burn and total score times, raw energy ± verifier SE, agreement with the previous combined pair and each other in nominal combined SE. Assess Hill fits at √n, 1% and 0.1% on the full stream and each of four consecutive non-overlapping windows of 65,536 draws per arm. Report largest contribution to variance, whole-chain sensitivity of the tail estimates, R-hat, ESS and any failures. These windows can be correlated.

Recompute local energies on the most extreme deviation from each block median alongside a fixed comparator (first draw of first chain in the block). Check the signed JAX expression and inspect whether determinant conditioning or polynomial cancellation accompanies large deviations. These deliberately selected points are diagnostic only. Never estimate a population prevalence from them.
