# Does the one-bohr allocation transfer?

Use the two archived FINAL states (200 multiplets) at 1.4 bohr. The 70-atom cell changes length and spacing. The 102-atom cell changes spacing. In each case start three independent copies and take **one backward two-site sweep** with the original 1e−9 growth operator, PureSVD, zero noise and a Davidson threshold of 1e−10. Use the 1e−17 operator and the measured norm to score each saved state. Also measure the source. Keep both signed differences even when another sweep hurts.

- F requests a uniform 200.
- A linearly interpolates the one-bohr H102 [A200 requests](../hchain-320/b200/caps.csv) at the same fractional cut position. No target spectrum or target energy enters.
- S tries a simple approximation motivated by the broad dome of that profile. The requested rank is proportional to the square root of sin(πi/N). This is a hypothesis about how to allocate storage, with no claim of a universal entanglement law.

For A and S take the largest scale in steps of 0.001 (before rounding the final ranks down) within 97% of the flat squared-rank sum. To make this comparison independent of the target tensors, truncate flat and scaled **planning** ranks at 3, 10, 35 and 126 on the four cuts nearest each end, and keep the first two at each end at 3 and 10. Use these boundary values from the physical single-orbital SU(2) sector counts. The actual flat sweep requests 200 throughout. Report actual sizes and peaks. No hard peak limit of 200 is implied for either adaptive arm.

The main test is whether A beats the matched F energy with no more spin-projected coefficients on **both** cells. Also compare A to the polished source. Apply the same comparisons to S. Report how much of the F-to-A gain S captures when A improves on F. Treat any later changes or additional sweeps as exploratory. Keep largest rank and reduced bytes separate from projected storage.

For the original one-bohr H102 cell, follow both U320 and G320 with a matched tight single-site sweep in the opposite direction, retaining the existing native per-bond caps. Compare with P320 and the previously saved states. Report any strict-320 and higher-peak improvements separately. No scorer claims.
