---
title: Joint endpoint forecasts of a fluid–crystal gap and its zero
origin: ours
source:
models: HEG2D
status: derived
checked_how: Codex, 2026-12-26 to 2026-12-27. Froze four rules from two independent direct batches per fitted endpoint and twist. Scored 31 and 32 at both sizes with joint covariance and a bounded sensitivity after conventional overlap failed at 64/30.
code: phase-gap-forecast
experiments:
experiment_log: X-heg-cross-motion
carries_to: HEG3D
carry_tried: no
added: 2026-12-27, Codex
---

Fix the cell, final twist and spin. Write $r=r_s$ in bohr, $D(r)=E_G-E_C$ and $H(r)=T_G-T_C$ in µHa/e for total and kinetic energy per electron. Positive $D$ favors the crystal. For states frozen in scaled coordinates at $a$, [Coulomb scaling](scaled-coordinate-rs-transfer.md) gives

$$
D_a(r)=(a/r)^2H(a)+(a/r)[D(a)-H(a)].
$$

It applies separately to each state including a fixed translation projector. Although the potential commutes with translation, projection can change the relative-coordinate distribution and hence the potential expectation. Keep both scaling powers in a projected-minus-pinned difference unless equality of those potential means is established.

For separately refitted endpoints use $Q(r)=r^2D(r)$ and $u=(r-30)/3$. The chord predicts $[(1-u)Q(30)+uQ(33)]/r^2$. An alternative interpolates $D$ with fraction $\log(r/30)/\log(33/30)$, the log-number-density fraction in 2D. Together with $D_{30},D_{33}$ these give four hypotheses for 31 and 32. Only the frozen-state scaling is exact under its assumptions.

For the chord or a frozen law take predicted $Q$ at 30 and 33 as $A$ and $A+B$. For log interpolation take predicted $D$ instead. A bracketed zero has coordinate $v=-A/B$ and differential $dv=-(dA+v\,dB)/B$. Convert by $r=30+3v$ or $30(33/30)^v$, respectively. Suppress the root if $|B|$ is within three chain or block errors of zero. A delta-method uncertainty quantifies sensitivity of this interpolation only.

[Forecast code](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/forecast.py#L122-L211) propagates the **shared** endpoint vector through every rule and residual. The frozen equal-twist 128/31 chord was [−.186 ± .097](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastFrozenR0R1.json) µHa/e. The observed conventional [Refit gap](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/panelR0R1.md) was −.180 ± .137 µHa/e. The ordinary 64/30 endpoint suffered a severe weight outlier.

For the bounded sensitivity, frozen before scoring the middle densities, [observed minus chord](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/residualsR0R1.json) was −.019 ± .251, −.318 ± .222, −.044 ± .176 and +.006 ± .156 µHa/e in order 64/31, 64/32, 128/31, 128/32. The post hoc $d^TC^+d$ for residual vector $d$ and estimated chain covariance $C$ was 2.28 for the chord, 3.05 for log density, .77 for frozen 30 and 3.78 for frozen 33. Each covariance had rank four. These correlated scores leave the law unresolved.

[Bounded chord roots](https://github.com/jjoshua2/open-problems/blob/114200bf94d21617df6fce2208ba53a50a8941bb/research/heg-periodic-fields/motion/data/forecastBoundScoreR0R1.json) were 30.377 ± .080 at 64 and 31.051 ± .047 at 128, a size shift of +.673 ± .093. These finite trial crossings give no thermodynamic transition estimate or evidence for an intermediate phase.

Our inference for HEG3D is to retain the same two homogeneity powers and recalibrate all endpoints.

[Research log](../../log/2026-12-27-X-heg-cross-motion-Codex.md)
