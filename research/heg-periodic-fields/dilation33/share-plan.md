# Does the last amplitude correction transfer between sizes?

The [reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-share33.md) follows [the original 33 study](https://github.com/jjoshua2/open-problems/blob/19d9902a6ee1e6742bf61385e89b2b08ddaf0cf4/research/heg-periodic-fields/dilation33/README.md). The first study is closed. Its Local performances are known. This is a post-study reuse of two existing test banks. All four 2060-coefficient fields were frozen in [5f522603](https://github.com/jjoshua2/open-problems/commit/5f522603e0a9ae04d8608505231cb0bd489c65c2). No tuning.

## Prediction and comparison

A useful angular correction may be intensive in its coefficients even though its raw log increment is extensive. For phase G or C and target N let $f_N$ be the original extensive feature vector, $(b_M,c_M)$ the slopes and center fitted at M. Use

$$a_{M\to N}=b_M^\top f_N - (N/M)c_M,\qquad h(x)=0.45\tanh(x/0.45).$$

Preserve the entire Carry parent, its final twist, phase, cell and projection. Test these log increments separately at 64 and 128, $M=192-N$.

| Name | Increment |
|---|---|
| none | 0 |
| local | $h(a_{N\to N})$ |
| other | $h(a_{M\to N})$ |
| shared | $h((a_{M\to N}+a_{N\to N})/2)$ |

The last row is one coefficient vector and one center per particle per phase. Compare other and shared with both none and local. Form the average before the nonlinearity. The shared fit relaxes the requirement to use only the other size. A benefit there would support pooling future fits. No new nodes are available to any of the three positive multipliers.

## Two independently sampled reference laws

Use Carry 2 (ordinary) and Local 0 (guided), in that order. Both are independent of training at both sizes. For source field $u_0$, target $u$, put $D=u-u_0$ and $w'=w e^{2D}$. Evaluate the signed ratio of $w'(E_0+K|\nabla D|^2)$ to $w'$ where $K=10^6/(2Nr_s^2)$ and $E_0$ is the sampled source local energy in µHa/e. The cross term between the two log gradients is essential. The [gradient price](README.md#refitting-the-amplitude) follows by integrating the product rule for the kinetic operator. For crystals the increment is translation invariant, so it factors identically at all origins. On Local, verify the reverse estimate of Carry against its original local energy under the same tilt. Their difference times the change of normalization recovers the earlier weak reverse check exactly. Keep every observation including sign changes.

Report savings (first minus second) for each comparison using paired chain deletion, blocks up to 2048, both starts, both time halves, signed weight tails, ratio split R-hat, peak influence and the complete leave-one-chain range. Pool only at equal twist weights, within a source. A useful improvement requires at least .01 µHa/e and more than three chain and maximum block errors independently on each source. Preserve the twist splits, null checks and failures. Do not use these tests for a new phase ranking. Limited to one derivative pass per source. See [replay](replay.md) for the original banks and thread limits.
