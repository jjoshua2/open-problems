# Where to put the bath sites in impurity DMRG

December 29, 2026 · [Reproduction commands and solver](https://github.com/jjoshua2/verifier/tree/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/experiments/impurity) · [All trials](trials.csv) · [Operator costs](operator_cost.csv) · [Research scorecards](cards/)

**Keep each bath near the impurity it couples to.** The prior F-135 loss concerned ordering by hybridization strength. It left open the separate question of whether different bath channels should be interleaved. Testing that question on the production Hamiltonians produced substantially lower trial energies at both bond budgets. The best spin-orbit 19 trial here still lies 1.703e-05 above the VarBench DMRG value. All results below are research only.

## Matched solver budgets

Each entry is the **total trial energy minus a fixed variational benchmark**. Lower is better. We used the verifier snapshot's [9](https://github.com/jjoshua2/verifier/blob/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/instances/Impurity/TB-DMFT-SOC_9.json) and [19](https://github.com/jjoshua2/verifier/blob/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/instances/Impurity/TB-DMFT-SOC_19.json) references −112.87177033736539 and −219.76691098485568. The public feed leaves the per-site field empty for impurities. That does not imply the absence of a published comparison. Neither reference is a proven ground energy.

| Bath sites per orbital | Bond cap | Sweep cap | Impurities first | Impurities centered (`wings`) | Baths next to their impurities (`arms`) | First gap / best gap |
|---:|---:|---:|---:|---:|---:|---:|
| 9 | 64 | 8 | 0.0043732 | 0.00021913 | 0.00013424 | 32.58× |
| 19 | 64 | 8 | 0.01257 | 0.0010852 | 0.000646 | 19.46× |
| 9 | 192 | 12 | 1.8811e-05 | 1.8892e-06 | 1.4085e-06 | 13.36× |
| 19 | 192 | 12 | 0.00016756 | 2.6042e-05 | 1.7028e-05 | 9.84× |

All three columns use real tensors in a rotated basis, the same total charge and block parity, the same initial occupied orbitals and solver settings (NumPy seed 7290). Each solver starts afresh. Restore the phases before export, reload the tensor train and use the **original complex Hamiltonian** with the exported site order. The published table uses the ungrouped verifier operator. The grouped contraction agrees within 6.0e-14 on all 27 trials. The energies have no sampling uncertainty at fixed tensors. One start per layout cannot measure variability across initializations or show convergence.

- The original order puts the three impurity sites before all three baths. The control named `real` changes neither parity nor phase convention relative to the two new orders.
- `wings` puts channel 0 and the negative-energy part of channel 1 to the left of the three impurities, the rest to the right. The levels with small absolute energy sit closest to the center.
- `arms` uses bath 0, impurity 0, impurity 1, bath 1, impurity 2, bath 2. Each bath puts its low absolute energies closest to its own impurity. This is still a one-dimensional chain.
- With no spin-orbit coupling at 9 baths, χ=64 and eight sweeps, sorting strongest first left a 0.0764 gap, alternating strong sites around the center left 0.00450, splitting by energy left 0.00331, and grouping by channel in `wings` left 0.000150. The original gap was 0.0756. These short runs include differences in convergence speed. The historical F-135 comparison used χ=400 and 20 sweeps. Our attempt at that larger non-SOC budget hit a memory limit before export, so the earlier high-budget ranking remains open.

**Evidence about representation cost.** In the χ=192 states, the largest sum of squared Schmidt coefficients beyond rank 64 fell from 5.55e−4 to 3.58e−5 on SOC 9 and from 2.97e−3 to 1.81e−4 on SOC 19 with `wings`. This measures how compressible each final state is. It cannot recover the weight already lost during optimization. [Cut spectra](cuts.json) contain the permutation, entropy in nats and tails after ranks 32 and 64. A zero tail at the χ cap is automatic.

**What would have picked the winner?** Summing cut entropies would have chosen the wrong layout on both χ=192 cells. On SOC 19, moving from `wings` to `arms` raised the sum from 13.56 to 17.66 nats while the worst tail after rank 64 fell from 1.81e−4 to 1.60e−4 and the energy gap shrank by 35%. On SOC 9 the sum rose from 8.77 to 9.14 while the tail fell from 3.58e−5 to 2.55e−5 and the gap shrank by 25%. Use the worst cut as a screening diagnostic alongside the energy. Two cells are too few to treat this as a universal rule.

## A surviving symmetry and a useful approximation

[The derivation](../../library/formulas/impurity-block-parity.md) distinguishes exact block parity from the choice of a real variational subspace. Block population can change by two. Enforcing the population itself would discard valid spin flips. The opposite parity at χ=64 gave much larger gaps (0.338 and 0.228). Check both sectors before inferring the physical ground state. At the same short budget the original complex and real searches were close, with no consistent advantage over charge alone. The layout comparisons keep these switches fixed.

[Checkpoint 84](soc.json) has even parity to 4e−12 despite a centered second moment of 0.085 in block population. A phase of i on both modes of orbital 1 and its bath makes the state almost real. Its overlap magnitude with its conjugate after rotation is 0.999999999994. The energy differs from the norm-weighted mean of the real and imaginary components by −2.05e−12. This supports testing a real optimizer, with no guarantee at equal bond dimension. The residual imaginary operator is nonzero.

## Keeping the verifier small

For bath sites to the left of an impurity, accumulate the weighted hopping operators into a shared channel ending on that impurity. For sites to its right, share the start and weight the closing terms. The parity strings are unchanged. The [channel count](../../library/code/impurity-order-and-replay.md) gives width at most 26 for these three-orbital stars. No singular values are dropped.

On the SOC 19 centered χ=192 state the width fell from 142 to 26. The block planner's count fell from 40.9 to 10.3 billion operations. One serial contraction took 1.71 s before and 0.44 s after, excluding planning. Timings in [the comparison](operator_cost.csv) are single observations on a shared CPU. The separate TeNPy optimizer still has its own cost. The best χ=192 `arms` runs took 141 and 545 seconds without the optional second moment. The corresponding original-order runs took 68 and 133 seconds including it. At χ=64 on SOC 19, the original and centered solver runs took 30 and 128 seconds including the optional second moment. There is no equal-time solver claim.

[All eight Hamiltonians](large.csv), including the actual 119- and 309-bath parameter files, gave widths 18 without SOC and 26 with SOC in the centered order. Six random complex one-electron probes per input agreed with the direct one-body matrix within 3.52e−14. Those probes check indexing, phases and hopping through 930 orbitals. They do not exercise interactions or solve the large ground states.

## Three queued checkpoints

[The replay](https://github.com/jjoshua2/verifier/tree/8e244ebe4978edc3c58c86a21d95807392e660a9) combines [verifier #3](https://github.com/quantum-many-body-leaderboard/verifier/pull/3) at `66161dc` and the block contraction from [#14](https://github.com/quantum-many-body-leaderboard/verifier/pull/14) at `62837b4`. Both upstream PRs and all three entries remain unchanged. Hash the HDF5 before scoring. Each of the six research cards passed. Each seed uses a deterministic contraction plus 512 direct Born samples with NetKet local energies. These are independent draws from the **same sampler**, with optional second moment disabled. The z scores compare each sampled mean to its contracted energy.

| Entry | File at entry head | Contracted total | Difference from filed | z (7291, 7292) |
|---|---|---:|---:|---:|
| [#82](https://github.com/quantum-many-body-leaderboard/open-problems/pull/82) | [TB-DMFT 9](https://github.com/quantum-many-body-leaderboard/open-problems/tree/8e1a584d9588c021240993e7551c43e8c09b88eb) | −112.90428524413691 | +4.26e−14 | −0.83, +0.14 |
| [#84](https://github.com/quantum-many-body-leaderboard/open-problems/pull/84) | [SOC 9](https://github.com/quantum-many-body-leaderboard/open-problems/tree/8bcddbb63d5159feb1ba85a32acf6eb02d1f0717) | −112.87177033766955 | −9.95e−14 | −0.58, +0.94 |
| [#119](https://github.com/quantum-many-body-leaderboard/open-problems/pull/119) | [TB-DMFT 19](https://github.com/quantum-many-body-leaderboard/open-problems/tree/884f3512a9bb66cd0873c789c5e630318f86c67d) | −224.33607130630057 | −2.84e−14 | −1.01, +1.08 |

The [raw cards](cards/) include hashes, errors and gates. Their older `variance_skipped` field prints an estimate even when the caller disabled it. The new runner reports this correctly. Automatic `new_record` fields compare to the snapshot. The tiny 3e−10 to 1.5e−9 differences relative to VarBench are effectively ties for physics. These replays give no official measurement.

## Checks, failures and next test

Run `python research/impurity-soc-oracle/check.py` in the research index to check stored hashes, energy comparisons, width and gate consistency. Use the linked verifier checkout for fresh evaluations. The two χ=192 `arms` checks per cell used seeds 7345 and 7401. Each draw used 512 samples.

- [Oracle tests](checks/tests.txt) compare all 4,096 columns in each six-orbital Fock problem with and without SOC, in three orders. The largest matrix-element discrepancy was 1.78e−14. The tests distinguish wrong spin roles, conjugated hybridization and flipped pair hops. Random complex-state first and second moments agree within 1e−10. [Full-size connection tests](connections.csv) compare 32 configurations per 9 and 19 Hamiltonian to both NetKet representations within 8.53e−14. NetKet suggests its fixed-count operator. Here the generic sparse term list uses much less padding, so the research code uses it and omits only zero matrix elements.
- The [complex local-energy counterexample](../../IMPURITY_VERIFICATION.md) still fails the pointwise imaginary gate even though its exact energy is zero. The measured imaginary mean was −0.0231 ± 0.0445. Preserve the rejection as a regression test pending a protocol decision. Entry 84 passed unchanged with worst absolute imaginary local energy 2.58e−7, well below 1.13e−4.
- [Pilot checks](checks/) cover the centered states at both budgets and the two higher-budget `arms` states. The centered SOC 19 χ=192 imaginary mean was 2.7 estimated standard errors from zero in 512 draws. A fresh 4,096-draw check gave (1.38 ± 15.78)e−9. The larger draw had a larger real-energy standard error, so use the direct contraction for small gaps.
- The combined NetKet and TeNPy suite exceeded memory in its dense Hubbard section. The core suite, 108 block comparisons, sign control, TeNPy snake and two-seed CLI calibration ran separately. The original CLI rejected a 4×4 J1J2 state two floating-point steps below its exact reference. [Backporting the existing research-stable rule](https://github.com/jjoshua2/verifier/commit/258ea18ac5d8f6cf3460ccd28be3dfa8a46914e2) fixed it. A 17-step undershoot still fails. The rule has no effect on these variational targets.
- Three solver jobs ended after writing their states (SOC 19 `arms` at 64 and `wings` at 192, plain 19 `wings` at 64). We reloaded those files and directly evaluated their energies and charges. The current driver skips the optional TeNPy second moment. Blank solver times indicate unavailable or noncomparable measurements. TeNPy warned that a future version will require explicit unit cell width. Its current chain default applies here.
- **Next experiment.** Compare the best two layouts at fixed CPU time on SOC 19, retaining wavefunctions at intermediate sweeps. Test a second start and complex refinement in both parities at the winning budget. A useful scale-up would carry the bounded operator into the optimizer and benchmark it before a 119-bath interacting run.
