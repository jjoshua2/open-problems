# Spin-adapted electron gas trials at melting

[Spin projection and derivations](projection.md) · [Why −1/32 is approximate](crowding.md) · [Square and cube corrections](trials.py) · [Reproduction](replay.sh) · [Two-twist data](data/comparison.json)

**A spin singlet built from the polarized fluid recovers 6.56 ± 1.81 µHa/e of the previous 11.63 ± 1.80 gap at 128 electrons and $r_s=32$.** The four-step motion was trained on 64 particles and frozen for 128. The best projected crystal remains lower. This is a variational comparison of a few trial families at two twists, with no thermodynamic extrapolation.

## What changed in the spin sector

All costs below are microhartrees per electron above the corresponding polarized fluid. Positive means worse. For the 128 entries take the arithmetic mean of twists 10 and 11. For the 64 motion and projection entries evaluate the second half of the chains, with the first half reserved for training. The parent in each paired cost uses the same samples. Tiny errors on differences do not apply to absolute energies or to the ground-state spectrum.

| Balanced state at 32 | Total spin | 64 cost | 128 mean cost |
|---|---|---:|---:|
| Original two-block fluid | unrestricted at fixed component | 14.28 ± 1.91 | 11.63 ± 1.80 |
| Spin-lowered polarized trial | $N/2$ | 0 exactly | 0 exactly |
| [One plane wave](data/magnon.json) | $N/2-1$ | 1.7011 | .3736 |
| [One with motion](data/motionFM32.json) | $N/2-1$ | .9331 ± .0016 | .1988 ± .0003 |
| [Two opposite waves](magnon.py) | $N/2-2$ | 3.5024 | .7584 |
| [Singlet, one step](singlet.py) | 0 | 14.416 ± .021 | 6.240 ± .011 |
| **[Singlet, four steps](deep.py)** | **0** | **11.708 ± .033** | **5.070 ± .009** |

Plane and opposite waves use all chains with no training. The one-deviation coefficients also reduced .5998 to .3225 at [108](data/motionhexFM0.json). Simply adding an exact saturated component to a true singlet produces a convex average of their energies by spin symmetry. It cannot beat both. The spin-adapted winding trial addresses the stronger question of total spin zero. It retains the polarized spatial nodes and gives a real spin-dependent factor with additional zeros. It is a long-wavelength spin texture in a fluid with no imposed charge lattice. It should not be identified with an ordinary paramagnetic Fermi liquid.

### A transferable equation

Take the parent determinant and correlations from the [previous fully polarized trial](../competition/phase.md). Transport coordinates in four successive steps

$$
y_i^{l+1}=y_i^l+\sum_{j\ne i}(y_i^l-y_j^l)\sum_a t_{la}(1-|y_i^l-y_j^l|^2/R_a^2)_+^3,
\quad R=(2.15,3.04,4.1,5.5).
$$

Use periodic images inside the support. Put the real spinor $(\cos(\theta_i/2),\sin(\theta_i/2))$ at angle $\theta_i=q\cdot y_i^4$ on each particle, then project onto total spin zero. The training objective is the trace $\sum_i|\nabla\theta_i|^2/(Nq^2)$, the unprojected kinetic cost relative to bare winding. This needs only positions. On 80 configurations from eight training chains it fell from 1 to .5580, .4750, .4583, .4532 for one to four [optimized steps](data/training.json). The first step in the energy table instead uses the one-deviation Ritz parameters. No projected energies entered the trace optimization. The projected energy uses the full derivative and norm, including the parent's local energy covariance.

Define $\eta=4r_s^2\Delta E/(5\times10^5 q^2)$. For four steps at 32, $\eta=.4230\pm.0012$ on 64 and $.4187\pm.0007$ on 128. Using .42 predicts costs within 1% here. The difference between sizes is resolved at about three sampling errors. This is a description of a specific family and wavevector, with $q$ measured in inverse scaled distance. Avoid interpreting it as a universal spin stiffness. In particular, using $q_{\min}\propto N^{-1/2}$ itself causes a vanishing cost per particle.

At 128 the spinor changes boundary signs, swapping 10 and 11. Final energies are −30035.70 ± 1.64 at 10 and −30038.75 ± 1.58 at 11. The gains over the old balanced trial at the same final twists are 4.58 and 8.55, respectively. At 64 the mean cost shrinks by about 2.57 relative to the old 14.28 gap. The old reference and held-out runs overlap, so this is descriptive. See the [quadrature checks and spin algebra](projection.md).

### Independent 64-electron pairing test

[Four groups of virtual orbitals](geminal.h) mixed into a symmetric geminal, with [three steps jointly adjusting amplitude and nodes](pairs.py). A common envelope and common backflow preserve spin exactly. Replacing the usual two spin-dependent cusp slopes by a common opposite-spin slope penalizes parallel-spin approaches. These trials provide a restricted singlet control. The dressed pair model restores spin dependence and relaxes total spin. The zero-virtual, spin-dependent limit recovers the PM orbitals. A raising-operator test on eight final configurations gave relative residual below $5\times10^{-14}$ for the pure AGP and .194 for the dressed AGP.

| Variant | No virtuals | Virtuals | Saving |
|---|---:|---:|---:|
| Spin pure | [−30033.92 ± 2.16](data/purebase.json) | [−30040.55 ± 1.41](data/pureagp.json) | 6.63 ± 2.58 |
| Spin dependent | [−30048.10 ± 1.23](data/dressbase.json) | [−30049.39 ± 1.45](data/dressagp.json) | 1.30 ± 1.91 |

Each final state used 16 new chains of 624 saves. The better of these two pairing trials has no resolved advantage over the original PM fluid. A cleaner successor would use a spin scalar operator distinguishing pair singlets from triplets to restore both cusp conditions.

## Crystals on matched lattices

At 128 we [transferred the 64 stripe](stripe.py) to both twists, then integrated common translations with the signed mixture from the previous study. This projects total momentum, leaving a fixed spin component. It does not project the stripe onto a total-spin singlet. The initial 12 chains per twist showed a time split of +3.17 SE on 10 and a start split of −2.67 SE on 11. [Longer repeats](repeat.py) used 14 new chains each, 3600 burn, 448 saves and spacing 6. Both repeat group and time contrasts are within one standard error. Average each twist by number of chains, retaining the first-run warnings. At 32 the stripe advantage over the polarized fluid was 5.52 ± 1.36 initially and 5.85 ± 1.36 on repeat, sharing the fluid reference. Projection recovered 3.97–4.31 across all four sets.

| $r_s$ | Old balanced minus singlet | Singlet minus polarized fluid | Polarized fluid minus stripe | Stripe minus polarized crystal |
|---:|---:|---:|---:|---:|
| 30 | 2.97 ± 2.11 | 5.817 ± .012 | .08 ± 1.45 | 4.53 ± 1.25 |
| 31 | 4.89 ± 1.93 | 5.425 ± .010 | 3.01 ± 1.33 | 4.32 ± 1.09 |
| 32 | 6.56 ± 1.81 | 5.070 ± .009 | 5.70 ± 1.25 | 4.07 ± .98 |
| 33 | 8.01 ± 1.72 | 4.748 ± .008 | 8.17 ± 1.20 | 3.80 ± .90 |

Only 32 was directly sampled. Other rows use [density transport](window.py) on those same chains with the extra spin-norm derivative included. The two twists are a useful control but do not determine a twist integral. The inherited reference includes a 128 FM 11 start contrast of +2.44 SE and a PM 10 contrast of −2.43 SE. Errors from block deletion exclude possible mixing, model, selection and finite-cell biases.

### A commensurate 120-degree control

Neither 64 nor 128 admits the exact three-sublattice order. The [108 cell](three.py) with rows $(12,-6),(6,6)$ preserves both parity and the color $i-j\bmod3$. All five use twist 10. The localized [complex determinant](helical.py) has site spinors proportional to $(1,\exp(2\pi i\,\mathrm{color}/3))$. Here the fixed balanced component is sampled. This differs from the long-wavelength total singlet above. The complex kinetic energy includes the phase gradient, and [projection](restore.py) uses complex endpoint products. The triangular Madelung check gave −1.106102586715 and a direct finite difference of the complex kinetic ratio differed by .000244 on a value of magnitude 314.

| 108 at 32 | Energy |
|---|---:|
| [Projected polarized crystal](data/projecthexWCfm0.json) | −30056.21 ± 1.65 |
| [Projected stripe](data/projecthexstripe0.json) | −30051.45 ± 1.70 |
| [Polarized fluid](data/hexFM0.json) | −30050.08 ± 1.26 |
| [Two-block fluid](data/hexPM0.json) | −30032.02 ± 2.36 |
| [Projected 120°, inherited](data/projecthexspiral0.json) | −30011.56 ± 2.92 |
| [Projected 120°, refit](data/projecthexspiral1.json) | −30019.79 ± 1.86 |

The initial spiral had a +2.81 SE time contrast. A [charge and spin pair refit](repair.py) predicted 11.08 ± 1.26 on held-out pinned data. Fresh projected sampling recovered 8.22 ± 3.46 and left a 31.67 ± 2.51 deficit to the stripe. The pinned phase contribution is 25.61 ± .84 after refit. Removing it by hand changes the state. Other 108 trials use transferred parameters, the balanced fluid has shell ambiguity, and this single twist with uneven optimization is exploratory.

## What the low modes say

At 128 the new singlet has $S_s(0)=0$ by construction and $S_s(q_{\min})/N\simeq .17506$ at 32. The [original balanced fluids](data/peaks.json) have .00225 and .00123 at the same vector. The pinned stripe peaks near .518 at its imposed ordering vector. The projected singlet's long-wave peak moves smoothly from about .17504 to .17507 across the transported range. It is built into the trial, and no trial with this peak wins against both the polarized fluid and a crystal. There is no positive evidence here for a separate intermediate phase. A more decisive comparison would vary the wavevector independently of system size, match the nodes and cusp flexibility, and repeat at more twists and at fixed physical wavevector.

Run [replay.sh](replay.sh) from the research root with the earlier banks, or use its parents option. Large banks and native libraries are regenerated locally. The [crowding tests](crowding.md) and [portable evaluators](trials.py) are separate square and cube results.
