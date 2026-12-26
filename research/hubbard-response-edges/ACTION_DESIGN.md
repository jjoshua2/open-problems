# Parent and bare Hamiltonian action study

26 December 2026. This follow-up uses the frozen samples from [DIRECT](DIRECT.md) and [BRIDGE](BRIDGE.md). These are **reused data**. The energies and old response-ratio tests on the bridge draws are already known. We have looked at partial direct-data regressions. The new action-based contrasts on the bridge rows have not been evaluated at this point. The live verifier pair stays on the raw 6×32 triple.

Let A be the response-corrected sum and B the bare sum with the same signed translations and weights. Use all eight terms on 6×16 and the 1, √2, 1 triple on 6×32. The frozen per-site reference e₀ is −.760047 or −.758635 respectively. Define z = 1 − B/A, r = 2z, L = 6 Ly and

    k = (HB − L e₀ B)/A

Partial regressions on the old direct draws indicate k and z are strongly anticorrelated. The approximate slope ratios suggest subtracting the component of k following the bare displacement by using k + 3z.

1. Primary test of this observable. Multiply A by 1 − .025 tanh((k + 3z)/(2 sqrt(L/96))). Compare to raw and to the old [pooled response ratio](pack_inverse.py). Use paired chain jackknifes on both 6×16 seeds separately and the 6×32 bridge. For further fitting use only the first 6×16 bridge group. Check transfer without refitting on the repeat 6×16 and on 6×32. Require three SE over the raw state on both transfer groups for a positive screen. Report absolute bond costs too. All inference is exploratory because these samples have been studied before.
2. Node release. Use A times 1 + (.055r + .026r²)/(1 + r²) − .016r. The last term can move zeros. On all 4,096 archived 6×16 direct draws and the first row of every eight-row group across all 64 direct 6×32 chains, sum every legal neighbor. Measure both the old ratios and this candidate. Compare to a single sampled edge and examine the variance near small denominators. Check a range of smooth response functions separately. No gate or record on this development set.
3. Also test whether the predictor adds anything to the expensive mixed step. Keep proposed and measured gains separate. No change to verifier settings for this study.
