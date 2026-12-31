# Short direct check of the shared crystal

**The 128-electron ordering remains unresolved.** In fresh sampling the fluid is lower by .760 ± .559 µHa/e, just 1.36 chain errors. Neither new paired correction reaches three chain errors. Twist 11 shows drift in both kinetic estimates and a Bragg difference by start. Treat the fresh gap as provisional. Keep the larger original [matched Local study](README.md#direct-measurements-after-matched-refitting) and both archived [paired comparisons](share.md).

The [crystal reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-sharedC128.md) followed [the fluid run](fresh.md). All spins up, triangular 128 torus, radius 33, fixed 50% sharing within each phase. No parameter passed between phases. New independent trajectories target each Shared state with its parent gradient guide. Crystal weights include both signed endpoints and the conditional three-anchor projection. Same burn and start split as the fluid, 1024 production cycles per crystal chain versus 4096 for the fluid. We retained all draws.

| Final twist | Fluid | Crystal | G minus C | Largest common block SE | Paired price saving in C | C kinetic balance |
|---|---:|---:|---:|---:|---:|---:|
| [10](data/directC10.json) | −29221.282 ± .348 | −29221.368 ± .796 | +.086 ± .868 | .777 | +.0054 ± .0236 | −9.91 ± 21.08 |
| [11](data/directC11.json) | −29221.316 ± .362 | −29219.710 ± .603 | −1.606 ± .703 | .695 | +.0277 ± .0142 | +21.63 ± 10.44 |
| [Equal](data/directC.json) | −29221.299 ± .251 | −29220.539 ± .499 | −.760 ± .559 | .501 | +.0165 ± .0138 | +5.86 ± 11.76 |

The crystal's independent raw saving against Local was **−.565 ± .511**. The paired raw saving was −.0303 ± .0507 and the paired price estimate +.0165 ± .0138. Their difference has SE .0484 and is consistent with zero. The price estimate only reaches 1.20 SE. Keep the reverse residual +.0462 ± .0471. The 16 chain deletions span [.0082, .0250] on price and [−.0592, −.0071] on raw. The twist 11 minus 10 difference in direct crystal estimates is +1.658 ± .998, much too noisy to distinguish a real twist effect. It should not be substituted into the previous [Local crystal bridge](twist.md). Both shared states have distinct order, with Bragg power .012108 ± .000060 in the fluid and .079694 ± .000437 in the crystal.

## The warnings persist under deletion

The [chain split audit](splitsC.py) recovers all split estimates on both original cards from the [10](data/directC10split.json) and [11](data/directC11split.json) chain-half sums, independently checking the 512-step block errors against the private observations. For 11, the early minus late kinetic contrast was −27.33 ± 5.91 and the potential gave +26.68 ± 5.81. Cancellation leaves a much smaller total energy change. The balance changed by −52.10 ± 14.73. Both uniform and ordered starts show it (−46.53 and −57.82). Removing any one chain leaves a balance shift between −59.51 and −40.63. The Bragg power difference between starts was −.002955 ± .000587. Its deletion interval is [−.003472, −.002668]. A clean total-energy trace would miss both effects. The corresponding twist 10 production card has no flags. Check longer chains before interpreting even an energy reversal.

Eight chains per twist, four uniform and four ordered. Crystal block widths 8, 32, 128 and 512 use all 8192 points on that twist. The corresponding fluid blocks use all 32768. A single deletion leaves 7168 or 28672 points on the affected twist. At width 512 the equal-twist C energy, gap and paired C price SE are .432, .501 and .0124. The largest C price block SE is .0128. Start and time splits of the gap are +1.096 ± 1.175 and +1.554 ± .908. For C price they are −.0140 ± .0302 and +.0050 ± .0241. Signed effective fractions ≥.658, sign ≥.993, largest normalized absolute weight .00198, maximum split R-hat 1.0040. C energy influence variances 1250 and 1175 (µHa/e)², correlation lengths 2.70 and 2.48, ESS/s 8.89 and 9.03. Maximum individual squared influence fraction .0242. HMC acceptance .424–.473, plain .214–.272. Longest hold 16 steps.

## Replay and next step

[Implementation](freshC.py) · [checksums](crystal.sha256) · [larger independent repeat](next.md). Launch index c4d9e684f71dda74c05abd2ff46a91f67613dfcf. Original double precision build with CPU affinity 16,18,20,26 nice 19. The [10](data/directC10test.json) and [11](data/directC11test.json) smoke trajectories matched the separate propagation driver and signed stencils within .00149 µHa/e. They have short-run R-hat and lag warnings and an influence warning on 11. No smoke observations enter the energy estimate. Measured C controls took 42.39 s, the two jobs 710.26 s, reduction 1.93 s and split audit .22 s. About .66 core hours and peak RSS 145852 KiB.

Run `bash dilation33/confirm.sh` for the compact checks. To reproduce this short sample, after the [original G jobs](fresh-plan.md) run the following with the same environment in a fresh export with no directC*.json files. Use the fixed seeds for historical replay only.

```bash
run_heg dilation33/freshC.py smoke
run_heg dilation33/freshC.py sample
run_heg dilation33/freshC.py reduce
run_heg dilation33/splitsC.py --save
```
