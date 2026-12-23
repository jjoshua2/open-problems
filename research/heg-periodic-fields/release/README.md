# Releasing the polarized nodes

At BCC54, Gamma, zero momentum and $r_s=90$, the spin singlet with two joint fits gives **−8456.914 ± .491 µHa/e**. That recovers **5.964 ± .729** of the old 11.999 gap, leaves **6.035 ± .561**, and closes **49.7% (SE 4.8 percentage points)**. [Combined readout](data/summary.json) · [checks](data/checks.json) · [derivation](method.md) · [replay](replay.sh)

## What accounts for the gain?

All new energies use fresh pinned chains and signed translation matrix elements. Each row compares independent chains. The twice-fitted rows share one singlet estimate. The old unrestricted reference and the polarized-node singlet had different optimization histories.

| BCC54 comparison | Singlet | Fixed spin component | Singlet minus fixed |
|---|---:|---:|---:|
| [Old winding](../winding/data/bccspin.json) and [two-sublattice](../winding/data/movefX90.json) | −8450.950 ± .539 | −8462.949 ± .272 | 11.999 ± .604 |
| Common charge envelope, [projected](data/spin.json) and [unprojected](data/raw.json) | −8452.34 ± .96 | −8453.28 ± .75 | +.95 ± 1.22 |
| One joint fit each | −8455.21 ± .72 | −8456.25 ± .71 | +1.03 ± 1.01 |
| Two fits, [identical parameters](data/frozen.json) from singlet | −8456.91 ± .49 | −8457.07 ± .55 | +.16 ± .74 |
| Two fits, [separate parameters](data/u2.json) | −8456.91 ± .49 | −8457.35 ± .51 | +.44 ± .71 |

[Independent NumPy check](data/independent.json) on three frozen confirmation points, including a translated point and both signs, used 19 direct Euler nodes, separate envelope contractions, a different Ewald splitting and finite differences. Maximum log error was 4.6e−13, gradient error 1.2e−8 and local-energy error .000043 µHa/e. It checks the local evaluator. The independent Monte Carlo runs use the same native code.

The [new audit](data/audit.json) of the full old fixed-component trial gave −8463.92 ± .80. The earlier [pinned run](../joint/data/fX90.json) had a +2.66 SE time split. The operational denominator stays fixed. For independent estimates $(a,b,u)$ of old singlet, old unrestricted and new singlet, the Jacobian row for $f=(a-u)/(a-b)$ is $(1-f,f,-1)/(a-b)$. The readout propagates the joint covariance of gain, remainder and fraction, conditional on frozen fits. There is no archived raw bank here for estimating correlations induced by earlier model selection.

**Spin restoration costs little at fixed orbitals and scalar envelope within these errors.** Even the unprojected scalar trial trails the old spin-dependent one. The remaining deficit could include lost correlation flexibility and incomplete optimization. Releasing zeros and changing the spatial family happened together. This experiment cannot assign a causal energy to a zero. No budget-matched retraining of the winding was done.

* [s2](data/s2.json) and [confirmation](data/confirm.json) gave −8456.89 ± .59 and −8456.94 ± .81. Both used the [same fit](data/fits1.json), each 16 × 448 after 1250 steps, stride 5. Combined kinetic balance −1.06 ± 3.31, pinned energy variance 1237 (µHa/e)², energy autocorrelation factor 2.44 saves, about 58 effective saves/s, signed weight fraction .958 and maximum absolute relative weight 2.33. Every chain saw both coloring extrema. The early [120-step pilot](data/pilot.json) gave −8446.30 ± 1.57, a warning against short runs.
* The [first update](data/fitspin.json) predicted a pinned gain of 6.15. The measured projected improvement was smaller. Both training halves agreed on the sign of the two displacements, while the shortest charge coefficient changed sign. A single amplitude-then-orbital block sweep on the same metric [lost 2.15 ± .83](data/alternate.json) to the joint step on new chains. Same number of evaluations, 22 vs 24 seconds, with no second metric evaluation between blocks. This is one comparison.
* A softer radial orbital and symmetric opposite-sublattice tails plus a third update predicted .52. The [two-sided estimate](data/bridge.json) was only **+.130 ± .087** saved, with overlap diagnostic .996. The [direct energy](data/vtest.json) was −8456.97 ± .61 and its start contrast was −2.21 SE. Keep the two-step state for verification.

## Melting controls

[Transfer](transfer.py) froze the 64/32 fit after two updates. Double centering constants and spin counts at 128, scale smooth pair coefficients by $\sqrt{r_s/32}$, use the physical cusp coefficient, keep all other continuous parameters and apply final twists directly. These are direct samples at each density with transferred parameters. Only 64/32 was optimized. The stripe axis is built into this collinear trial.

| Cell, final twist | $r_s$ | µHa/e | Charge Bragg / N | Spin stripe / N |
|---|---:|---:|---:|---:|
| 64, 10 | 30 | −31907.32 ± 2.06 | .0908 ± .0029 | .175 ± .012 |
| 64, 10 | 31 | −30959.20 ± 1.49 | .0958 ± .0019 | .191 ± .019 |
| 64, 10, longer repeat | 32 | −30058.19 ± 1.75 | .0914 ± .0016 | .176 ± .009 |
| 64, 10 | 33 | −29213.19 ± 1.60 | .0924 ± .0024 | .167 ± .017 |
| 128, 10 | 32 | −30039.96 ± 2.69 | .0793 ± .0021 | .212 ± .035 |
| 128, 11 | 32 | −30043.05 ± 2.70 | .0831 ± .0017 | .167 ± .041 |

The 64 repeat trails the [polarized crystal](../competition/phase.md) by 10.49 ± 1.95. At 128 the equal-twist mean −30041.50 ± 1.91 trails the [old locked singlet](../winding/data/summary.json) by 7.45 ± 2.08. **Exploratory only.** The 128 runs have 96 saves/chain, coloring autocorrelation sums of 62–65 saves truncated at lag 40, some chains spanning only 6 of 64 steps, and a −2.32 SE energy time split at 11. The first 64/32 run had +2.70 SE, the [repeat](data/Trepeat.json) +.59. At 31 the coloring start split was −2.18 SE. Initial translation seeds overlapped the next density or twist's starting stream. All six transfer integrals were redrawn with distinct seeds on the original pinned banks. The initial estimates remain in the corresponding JSON. Energy-weight ESS does not diagnose spin equilibration.

**A large connected quadrupole can arise in a projected stripe.** [Observables](data/observables.json) include $q_{min}$ and the common fixed $|q_M|=1.90463$ in scaled units. At 64/32 the connected disjoint spin quadrupole times N is 4.71 ± .31. Ordered-center disjoint alignment hardly falls from 2.5–4.5 to 4.5–6.5. At 128 the global values are 9.8 ± 2.4 and 11.9 ± 4.4. A randomly oriented rigid Néel vector gives $S_z(M)/N\propto\cos^2\theta$, so its relative variance would be $4/5$. The 64 repeat gives .770 ± .067. Regressing the complex quadrupole on this stripe intensity explains 76% of its variance at 64 and about 88% at 128. The residual N-scaled variances are 1.71 ± .05, 1.50 ± .17 and 1.66 ± .17. This is a descriptive same-bank diagnostic, with shared Fourier modes. The exact free finite-cell values for the **unregressed** statistic are .896, .889 and .891. Recombining the earlier interpolation terms reproduces the archived middle contrast within $2\times10^{-16}$ and the sixth-order nonlinear sum within $2\times10^{-11}$. This checks compact-output arithmetic only. No additional phase or transition density follows.

## The two cusps and the next run

The [gated correction](method.md) fixes **both** leading cusp slopes without using a measured spin label. It costs [.385 ± .120](data/repairBridge.json) on the 3D two-sided bridge. The first direct run had a +3.52 SE time split. [Independent repeat](data/repair2Bridge.json) with different chains on both sides found a cost of .425 ± .094 and the [new direct run](data/repair2.json) had a +1.69 SE split. These errors apply to the differences. The correction extending to 1.3 scaled units has a bulk cost without compensation. Next shrink its range, keep the slope fixed and eliminate the common amplitude and two smooth backflows again.

Start at the research root with Python 3, NumPy, SciPy, GNU C++17, OpenMP and OpenBLAS development files. The tests use the locally rebuilt libraries, including the existing Ewald and correlation sources. No GPU, JAX, original banks or recursive replay required.

```bash
cd /tmp/heg-release/research/heg-periodic-fields
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=16
bash release/replay.sh checks
# To regenerate this study, including the fits, from the parent JSON
bash release/replay.sh all
# Independent longer experiments, sequential
bash release/replay.sh long3
bash release/replay.sh long2
```

Each command rebuilds the three libraries. Run one at a time. The default full replay rewrites local research JSON and ignored work/ banks. The compact results include parameters, draw seeds and run specifications. Translation seed is draw seed plus one unless the run is 128 or partial, when the offset is one million. The original shift diagnostics are historical. For a particular bank inspect `release/data/<name>.json`. Axis order in the local NPZ is chain, time, then electron and scaled Cartesian component for x. The eight columns in rows are signed weight, translated energy, translated kinetic, translated balance, pinned energy, pinned balance, minimum-cancellation diagnostic $|\sum a_i|/\sum |a_i|$ at the sampled configuration, and k. Saved per-chain energy ratios are diagnostic. The pooled readout uses ratios of sums. The correlation factor uses paired lags until the first nonpositive pair or 40 lags. Weight ESS is separate.

* Grok should independently implement or check **State(54, 'pure') with data/fits1.json** in [run.py](run.py). Input is spin-up first and in $x/r_s$. Use mode 2, signed primitive-cell projection and the full pencil. The old square evaluator [make_square(114, xp)](../winding/rtrial.py) takes bohr and is a separate task. There is no new record claim.
* Long3 uses two singlet banks plus the identical fixed-component control. Expect about 5–9 minutes total at the measured 16-thread rates. Long2 uses the partial refresh on both final twists, about 19–23 minutes total. Allow roughly 2 GiB peak memory and 250 MiB disk for these serial commands. Rates vary with contention. The largest primary short energy job used about 160 MiB RSS. Inspect the spans and autocorrelations of both k and its distance from the center, and time and start contrasts, before combining. These longer jobs are prepared only.
* A useful next comparison would refit the old winding and the released state at equal cost, then test the charge and spin responses against independently optimized fluids, partially polarized trials and a noncollinear 108 state. For the latter project both Euler phases. Neither the old axis surrogate nor the scalar trace optimum was used to predict released-node energies. Separate a moving stripe axis from independent bond fluctuations on held-out chains, extend twist coverage and repeat at a third size before interpreting a phase advantage.
