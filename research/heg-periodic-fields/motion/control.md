# Does a kinetic control explain the Cross fluid discrepancy?

[control.py](control.py) tests one fixed polarized state at 128/31. Use both final twists with equal weight. This is a post-hoc diagnostic prompted by a difference between direct and tilted energy estimates. The direct holdout energies were already visible. No state parameters change.

From the HEG research root, freeze the two coefficients before looking at fresh tilted results. Once [guidecheck.py](guidecheck.py) has saved replicates 13 and 14, run the second step.

~~~bash
source motion/env.sh
nice -n 18 python3 motion/control.py fit
# After both new replicates and twists have been checked
nice -n 18 python3 motion/control.py score
~~~

The fit needs only the [readout](readout.py) and guidecheck per-job JSONs. Scoring also reads the `rows` and direct `bound` arrays from existing banks. It runs no sampler or wavefunction evaluations. Outputs are `motion/data/controlFit.json` and `motion/data/control.json`. The script checks state hashes, chain IDs, seeds, pilot file hashes and chain totals.

## Two kinetic checks

With positions in $r_s$ units, let $g=\nabla\log|\psi|$, $q=g^\mathsf{T}g$, $K=10^6/(2Nr_s^2)$, $T=-K(\Delta\log|\psi|+q)$, $E=T+V$ and $B=T-Kq$. Energies are in µHa/e. The integral of a periodic divergence gives
$$
 \left\langle-K(\nabla\cdot F+2g\cdot F)\right\rangle_{\psi^2}=0.
$$
Taking $F=g$ gives $B$. At normal distance $d$ from a regular simple node, $q\sim d^{-2}$, typically $E=O(d^{-1})$ and $B\sim-K/d^2$. The direct energy has finite local second moment there. The direct balance estimate has a divergent second moment, so adding a nonzero multiple of raw B to the direct energy would make its error worse asymptotically.

* **Direct control** uses $F=Hg$, $H=1/(1+q/(5N))$. The resulting $C=H[B+2K(1-H)\hat g^\mathsf{T}(\nabla g)\hat g]$ tends to $-3K(5N)$ at a regular node. This can reduce bulk fluctuations but leaves a simple energy pole. The [saved implementation](../day/sample2.py) estimates the curvature with gradient probes at $X\pm2\times10^{-5}\hat g$. The analytic control is regular at simple nodes. A finite-difference probe can land near another zero and introduce its own pole, and the numerical control need not have exactly zero mean. Inspect leverage and control mean before interpreting any variance reduction.
* **Guide control** uses $C=B$ on the [tilted law](../grid/umbrella.md) proportional to $\psi^2(1+q/c)$ with $c=3N$. Divide weighted means by the mean of $w=(1+q/c)^{-1}$. The code checks $wB=w(T+Kc)-Kc$ on every row, including the tail. Both $wE$ and $wB$ stay finite at a regular simple node. Raw direct B remains a descriptive comparison only.

For each sampler separately fit $\beta=\sum_j S_{EC,j}/\sum_j S_{CC,j}$ with $S_j$ the joint delete-chain covariance of the two means within job $j$. This minimizes the estimated variance of the equal-job average of $E-\beta C$. There is one coefficient per sampler shared across both twists. The direct pilot is X0–2 and the tilted pilot is 11–12. The reported `betaWithoutJob` and the largest fraction of the fitted control variance from one centered deletion check sign stability and leverage. Scoring fixes these coefficients for X3–5 and 13–14 respectively. `change` is adjusted minus raw, $-\beta C$. Inspect the held-out correlation sign, control mean, paired change and `seRatio`. Pilot error estimates condition on estimated coefficients and serve only to describe the fit.

## A bank-only estimator with no simple nodal energy pole

Recover $q=(T-B)/K$ on every row. With $s=30N/(30N+q)$ and fixed $E_*=-30956.5$ µHa/e, use
$$
 E_{\rm part}=E_*+\langle s(E-E_*)\rangle_D+
                    \langle (1-s)(E-E_*)\rangle_G,\qquad
 B_{\rm part}=\langle s B\rangle_D+\langle(1-s)B\rangle_G .
$$
D is a direct mean and G a self-normalized estimate of the **same** physical expectation on independent guided draws. Both identities follow from $s+(1-s)=1$. The scale is the existing [guide tail threshold](guidecheck.py). The reference is a fixed rounded value near the earlier energy, used to reduce sensitivity to partition mass noise. A common shift of the reference does not change the population target. Self-normalized ratios retain finite-sample bias.

At a regular simple node $s,w=O(d^2)$. The energy terms vanish linearly or faster on both samplers and kinetic terms stay finite. This argument covers neither coincident gradient and amplitude zeros nor other singularities. All observations enter. The smooth weights assign more of the nodal region to the guide. `coreE` and `tailE` denote the two pieces of $E-E_*$ evaluated under **each** law. Thus the direct-minus-guide energy discrepancy splits exactly into two correlated contributions. The core difference equals partition minus guide and the tail difference equals direct minus partition. The same holds for B. Only the partition, guide and direct core have the regular-node finite variance argument for B. In particular, a small empirical SE for the **difference** of the B tails is insufficient evidence.

## Reading the report

`pilot` and `holdout` show equal-batch absolute values and direct minus guide differences for twists 10 and 11 and their mean. [stats31.py](../guide31/stats31.py) jointly deletes whole chains inside each job and checks lag and block errors and start and time splits. `jointCovariance` follows `jointOrder` and retains the dependence of the partition on both samplers. `deltaCovariance` follows `fields` and applies to direct-minus-guide quantities. The two `control` columns estimate distinct zero-moment identities. Their numerical difference has no kinetic-balance interpretation. `jobs` includes signed peak influence with zero-based chain and draw indices, fractions of squared influence from that draw and from $q>30N$, and the largest fraction of chain variance from one deletion.

Compare raw and controlled differences on the holdout without choosing a favorable sign or refitting. Large raw B leverage and a small partition B can be consistent with undersampling of a rare gradient tail. A persistent core energy difference requires other checks of mixing, support and implementation. These diagnostics share observations. They cannot independently confirm a new variational energy or resolve melting.

## A possible direct-only test

If guided draws are unavailable, a different analytic control could cancel the energy pole itself. At $q=0$ define $A=0$. Else take
$$
 A=\left(1-\frac{30N}{q}\right)_+^3,\qquad
 U=\frac{(E-E_*)A}{2q}g,\qquad C_U=\nabla\cdot U+2g\cdot U.
$$
Extend $U$ by zero off its support. With $E=a/d+O(1)$ and $g=\hat n/d+O(1)$, $U=a\hat n/2+O(d)$ has a smooth continuation at a regular node. Thus $2g\cdot U=A(E-E_*)$ cancels the pole in $E-C_U$ and the remaining divergence is locally finite under these assumptions. The integral of $\nabla\cdot(\psi^2U)$ vanishes with periodic products and no singular boundary flux. The cutoff makes extra derivative work specific to high-score frames. Testing this proposal needs the directional derivative of local energy as well as score curvature. It is absent from the saved rows and from the current comparison. A naive finite difference across a pole can reintroduce singularities.
