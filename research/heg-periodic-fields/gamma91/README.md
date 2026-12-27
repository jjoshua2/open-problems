# Releasing the origin of a polarized triangular crystal at 91/40

**The crystal loses on this cell.** For 91 up, zero down, triangular Gamma at $r_s=40$, the frozen C trial is **15.283 ± .204 µHa/e above** the reference −24442.0227 ± .07906 when pinned and **11.919 ± .248 above** after projecting to zero total momentum. Loss errors combine independent reference and simulation errors in quadrature. Translation accounts for about one fifth of this discrepancy. There is no matched fluid comparison here to identify a melting point.

| Trial and bank | Pinned energy | Continuous translation projection | Paired gain |
|---|---:|---:|---:|
| [Transfer A](../day/data/g91fitA.json) | −24425.945 ± .333 | [−24429.485 ± .475](data/shiftg91fitAg0.json) | 3.540 ± .238 |
| [First refit B](../day/data/g91fitB.json) | −24427.147 ± .146 | [−24430.676 ± .232](data/shiftg91fitBg0.json) | 3.529 ± .157 |
| [Second refit C](../day/data/g91testC.json) | −24426.740 ± .188 | [−24430.104 ± .235](data/shiftg91testCg0.json) | 3.364 ± .107 |

All entries are µHa/e with delete-one-chain jackknife errors. Each bank uses a new seed. A and B then trained their successors. B's lowest projected estimate still misses by 11.346 ± .245 and has no fresh selected-state confirmation. The [joint fits](opt91.md) predicted pinned gains of 1.316 and .423 on their training subsets. The observed changes were +1.202 then −.407. The second direction did not show a gain despite .996 weight ESS on its training probe. These data do not resolve a small B–C difference.

[Transfer A](../day/data/g91A.json) starts from [128/33](../day/data/mxC128r33Refit.json). Multiply the Gaussian precision, radial weights and interpolated density coefficients by $\sqrt{40/33}$ and the three gate offsets by $91/128$. Use 91 periodic site orbitals with primitive rows $C=U^{-1}L$ for $U=((9,1),(-1,10))$ and 60° supercell rows $L$ of area $91\pi$ in scaled coordinates. A primitive translation permutes the sites in odd cycles with positive sign. Individual wraps and particle swaps check the signed state. Each fit varies backflow, localization, scalar and Fourier terms jointly on 6,144 positions.

## What projection changes

For a uniform average $P$ over a translation subgroup, $P^2=P$ and $[H,P]=0$. Thus
$E_P=\langle f|HP|f\rangle/\langle f|P|f\rangle$.
[shift91.py](shift91.py) estimates both terms from the same pinned draws with signed endpoint products. Its proposal mixes a localized midpoint (mass .65) and uniform endpoint shifts (.175 per endpoint), bounding absolute weights by $1/.35$. Grid 1 reproduced the [pilot](data/shiftg91pilotg1.json) exactly. The [5×5 subgroup](data/shiftg91testCg5.json) saved 2.028 ± .106 on C yet retained center-of-mass kinetic energy 1.499 ± .040. Continuous averaging reduced that diagnostic from 3.476 ± .028 to .029 ± .033, consistent with exact zero. The analogous A residual −.122 ± .045 and A projected time split .884 ± .398 are warnings. The projected gain need not equal the pinned center-of-mass energy because projection also changes the shape distribution.

The [origin-following trials](transl91.md) give a second control. Both have zero total gradient to rounding. The seven-point signed sum beat a single anchored point by 2.022 ± .441, but its difference from continuous projection was −.669 ± 1.046 on this [shared 12×96 subset](data/translg91testCr01p96a4s60000201w0.068H.json). This is reweighting with auxiliary offsets. It needs direct confirmation. Both close-pair scans missed the target slope of $\log|\psi|-\log r$ by −.01330 after extrapolation. The scalar cusp supplies $40/3$, but the inherited radial backflow has $\eta'(0)=r_c^2(3p_{73}-r_c p_{74})\ne0$. Test a short repair $-\eta'(0)r(1-r/a)_+^3$ in the displacement coefficient and repeat over several directions and pair environments. There is no evidence that this local defect explains the energy loss.

## Numerical checks

The C test used 12 independent HMC chains with alternating .36 and .142 site jitter, 1,440 warmup trajectories and 3,072 retained per chain. Acceptance was .887. Every first-star trace changed at least 2,703 times. The normalized first-star power was .10312 ± .00046. The maximum energy SE over blocks of 8–1,024 draws was .211 pinned and .242 projected. Estimated autocorrelation factors were 1.56 and 1.36. The projected influence variance was 1,425 (µHa/e)², signed weight ESS fraction .667, average sign .995 and largest absolute weight 31.16 times the mean. Projected start and time contrasts were −.296 ± .485 and −.369 ± .428. The pinned and projected Laplacian minus gradient kinetic estimates were +7.90 ± 4.45 and +5.68 ± 4.53. The projected check uses gradients at opposite endpoints. These controls cover two localized starts only.

The [independent JAX and Ewald audit](data/parityA.json) covered transfer A only. Eight fixed points matched native signs and local energies within $1.4\times10^{-9}$ µHa/e, with $K=5\times10^5/(91\cdot40^2)$ multiplying the negative scaled Laplacian ratio and Coulomb energy scaled by $10^6/(91\cdot40)$. No independent C energy or compression panel was run. The first pilot stopped while serializing a duplicate count. The corrected rerun used the same seed and counted once.

## Replay

Run from the HEG research root in a disposable checkout. These commands use fresh names to protect the archived fits. See [JAX dependencies](jax91.md). Use an available four-core CPU set for `HEG_CORES` and a CPU JAX environment for `HEG_JAX_PYTHON`. The measured successful stages totaled about 16½ minutes with four CPU threads, excluding the build and original donor training. Peak reported process RSS was 758,000 KiB for JAX and under 306,000 KiB for native stages.

```bash
source gamma91/env.sh
research_cpu gamma91/build91.py
research_cpu gamma91/sample91.py rp91A --init
research_cpu gamma91/sample91.py rp91pilot rp91A --seed 51700001 --count 128 --burn 192
research_cpu gamma91/shift91.py rp91pilot 1 0
jax_cpu gamma91/test91.py --fit rp91A --bank work/day/rp91pilot.npz \
  --save work/gamma91/rp91A.npz --json gamma91/data/rp91parityA.json
research_cpu gamma91/sample91.py rp91fitA rp91A --seed 51700100
research_cpu gamma91/shift91.py rp91fitA 0
research_cpu gamma91/opt91.py rp91fitA rp91B --fourier --stride 3
research_cpu gamma91/sample91.py rp91fitB rp91B --seed 51700101 --count 2048
research_cpu gamma91/shift91.py rp91fitB 0
research_cpu gamma91/opt91.py rp91fitB rp91C --fourier --stride 4 --ridge .035
research_cpu gamma91/sample91.py rp91testC rp91C --seed 51700201 --burn 1440 --count 3072
research_cpu gamma91/shift91.py rp91testC 0 5
research_cpu gamma91/transl91.py rp91testC --per 96 --width .068 --seed 60000201 \
  --extra 4 --test --haar
```
