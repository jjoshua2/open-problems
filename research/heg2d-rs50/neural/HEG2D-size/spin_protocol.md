# Three prospective spin tests with identical input coefficients

All at N=26, radius 22, both spin populations closed. Use the normalized balanced checkpoint from the same 26/30 source for all three, without reoptimizing the input. Only occupied disks and spin labels change. Seeds 1780500, 1780600, 1780700. No restart. Same schedule and safeguards as wave_lock.md, 24 alternating independent starts, 4800 warmup, stride 64, 80 saved, movement required, minimum ESS .15, maximum chain mass .25, rank/folded R-hat 1.05, time and start splits at most 3 SE, negative compression tests and keep failures. Use the larger of blocks and chain jackknife. Exclude failed contrasts, report flags even when another contrast remains usable.

The old 26/15 imbalance and earlier spin tests informed model choice. Predict M,A relative to the measured 50 balanced at 22, adding the conditional force projection of the spin term with the balanced HNC hole and the finite ideal exchange correction through eight shells. This is an anchored prediction. For I use the earlier equal-variance width, no target inputs. Test M and A each within 10 µHa/e and I within 3. Test spin differences from the new balanced case separately, same tolerances with spin_change. Report G by addition. Compare plain, two-hole, root and matrix alternatives descriptively.

Second intervention at fixed nodes adds the ideal RPA difference minus the bare projected spin term through eight charge shells. Price the contrast against unchanged coefficients using the full-strain oscillator. Require M,A changes each within max(5,20% of forecast), I within 3. No test on the balanced identity. Also test whether the flat-source profile saves against H/3 (expect positive, matched source since we keep all radial channels). Compare the neutral profile. Preserve relative energy and cost results separately.

| Up, down | M | A | I | Spin ΔM | Spin ΔA | Spin ΔI | Imposed ΔM | Imposed ΔA | Imposed ΔI |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 13,13 | −5.94 | −35.01 | 52.81 | 0 | 0 | 0 | 0 | 0 | 0 |
| 21,5 | −8.63 | −33.72 | 52.93 | −2.69 | 1.29 | .40 | 30.99 | −28.87 | −1.16 |
| 25,1 | −10.09 | −32.52 | 53.11 | −4.16 | 2.50 | .80 | 68.45 | −67.39 | −2.57 |
