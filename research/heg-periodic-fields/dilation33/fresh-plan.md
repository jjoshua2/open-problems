# Direct confirmation of the shared 128 fluid at radius 33

[Reservation](https://github.com/jjoshua2/open-problems/blob/research-index/claims/X-heg-shared128.md) after the [cross-size replay](share.md). The independently fitted Local fluid gave −29220.862 ± .121 µHa/e, with twist 11 higher than 10 by 1.058 ± .241. On earlier paths the 50% update saved .0306 ± .0052 and .0295 ± .0050 µHa/e, almost equally on each twist. Test this selected change on independent chains. No change to the cap, coefficients, density-specific parent or optimization. The crystal comparison remains the one reported for Local. This follow-up uses the remaining budget for the sign of the fluid twist contrast.

Use [fresh128.py](fresh128.py) with the [33 sampler](sample.py) at 128, all spins up. Directly sample the shared amplitude with the same gradient guide and full acceptance as Local. Exactly 8 chains per twist with four uniform and four ordered starts. After 96 initial Metropolis sweeps burn 4096 cycles and retain 4096 per chain. Use seeds 94200100 and 94200101. Independent controls at +1000000 with 128 warm and 32 retained cycles compare paths to a second driver, check wraps, signs, derivatives and at each size of the displacement compare the active field to the earlier fused replay.

On each fresh path measure the full Shared energy and the local-fit energy at the same coordinates. Write $D=U_{shared}-U_{local}$, $P=10^6|\nabla D|^2/(2Nr_s^2)$. Apply the signed ratio under $w\exp(-2D)$ to the local-fit energy to recover L. Subtract the raw Shared energy for the paired raw check and the mean of $E_{local}+P$ under w for the paired price check. Also compare with the historical independent absolute energies. Preserve B and weak residuals, inverse ratio R-hat, weights, point influences, raw traces and deletions. Test the two twists at equal weight. The gain criterion is >.01 µHa/e and >3 chain and largest block SE on the paired price contrast. Separately check the sign of the raw 11 minus 10 contrast against 3 errors. Any uncompleted job remains unscored. Report all 32768 observations per production block calculation, blocks 8 through 2048, and a common width 512. A deletion always leaves 7 × 4096 in that stratum.

Use the [original build](replay.md) in a fresh export with access to the frozen Local fit files, no fresh*.json output and no fresh128 banks. No GPU. Run one group after the other.

```bash
source flex24/env.sh
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH=dilation33:range12:$PYTHONPATH
sha256sum --quiet -c work/dilation33/build.sha256
run_heg dilation33/fresh128.py smoke
run_heg dilation33/fresh128.py sample
run_heg dilation33/fresh128.py reduce
```

Check the stored compact calculation with just the reduce command. The last reduction requires the original 33 archive for raw and source comparisons.
