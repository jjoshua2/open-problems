# Collective modes on the 26-electron square cell

All quantum differences below use candidate minus reference in microhartree per electron. Negative is favorable. These are research calculations on two distinct frozen [box checkpoints](../grouped-results). Neither their mean nor a paired difference is a new leaderboard score.

## Classical Coulomb calculation

[Enumerating](../square26_modes.py) triangular integer matrices of determinant 26 gives 42 compatible Bravais subgroups before identifying square symmetries. Every one has a negative curvature direction. The best Bravais energy has a representative with reciprocal vectors A = (3, −4), B = (2, 6) and C = A+B. Its lowest displacement pair has wave vector (2, 1) and polarization approximately (−0.4805, 0.8770). Unconstrained relaxation seeded along this mode lowers the classical potential by 11.14624 µHa/e. Four harmonics recover 99.38% of that particular drop. This tests one basin of a classical potential. It gives no bound on the quantum energy gain. [Coordinates and eigenvalues](classical.json)

## Quantum amplitude experiment

We multiply each state by exp(F d). Features use normalized particle densities ρ(k) = Σ exp(2πi k·x)/√26 for fractional x. [The feature code](../modes.py) takes the real part and averages over the symmetries of the square. Each product has zero net wave vector. This preserves particle exchange and translation symmetries and leaves the nodes fixed.

The power control uses four orbits with representatives A, (5, 0), C, B. The full model adds three products with vectors (A+iq, B−iq, −C) for i = 0, ±1 and six with (G+iq, G−iq, −G, −G) for G = A, B, C and i = 1, 2. Both arms use one damped quadratic fit per checkpoint. See [fit_modes.py](../fit_modes.py).

| Change | Local energy | Integration by parts |
|---|---:|---:|
| Four powers vs frozen | +0.0024 ± 0.0184 | −0.0106 ± 0.0119 |
| All thirteen vs frozen | +0.0242 ± 0.0414 | −0.0211 ± 0.0165 |
| Extra nine vs four powers | +0.0218 ± 0.0332 | −0.0106 ± 0.0116 |

No resolved benefit. The full local and integration-by-parts estimates differ by 0.0453 ± 0.0365 on the same samples. Minimum normalized weight overlap is 0.9987. [JAX parity checks](https://github.com/jjoshua2/open-problems/actions/runs/49453645976) on 16 evaluations gave maximum energy error below 2.8e−14 Ha/e. This tests the implementation, not sampling convergence.

## Exploratory coordinate derivatives

For an infinitesimal coordinate displacement u the score is O = u·∇ log|ψ|. [shear.py](../shear.py) reports 2 cov(E, O)/sd(O), the energy slope per unit standard deviation of the log-amplitude perturbation. It uses all eight original seeds, with 96 independent chains per checkpoint and a delete-one-chain jackknife. These are screening measurements. A slope is not a finite energy reduction. Near-node tails can make the jackknife optimistic.

| Direction | 310052 | 685120 |
|---|---:|---:|
| Longitudinal pair | −15.24 ± 1.06 | −7.65 ± 1.15 |
| Transverse pair | +0.15 ± 1.19 | +1.24 ± 1.10 |
| Longitudinal sidebands | −0.68 ± 0.95 | −0.74 ± 1.04 |
| Transverse sidebands | +0.56 ± 1.11 | +0.85 ± 1.19 |

The longitudinal pair direction is the clearest follow-up. The sign repeats in each half of both datasets. The finite test below measures one step along this direction. [Detailed diagnostics](shear.json)

## Fresh low-shell and coordinate tests

The original analytic Jastrow coefficients had been frozen while training the neural part. We used all eight initial seeds for exploratory screening and refitting, including the four seeds previously reserved to evaluate the high-frequency models. We then evaluated these new candidates on **four additional seeds**, 38,400 configurations in total. [Fitted coefficients committed before scoring](https://github.com/jjoshua2/open-problems/commit/75cd464798ef5bffefaeb744d76aa98bd13f31c2). All four refits replace entries in the existing p array and add zero parameters. They are loaded using [state_learned.py](../state_learned.py). The finite coordinate trial is separate and starts from each unmodified box checkpoint.

| Change relative to its own frozen state | 310052 | 685120 | Equal mean |
|---|---:|---:|---:|
| Charge at squared wave number 5 alone | −0.035 ± 0.037 | +0.006 ± 0.010 | −0.014 ± 0.021 |
| Eight charge shells | −0.008 ± 0.059 | +0.047 ± 0.052 | +0.019 ± 0.039 |
| Eight spin shells | −0.802 ± 0.261 | −0.232 ± 0.106 | −0.517 ± 0.285 |
| Charge and spin together | −0.799 ± 0.296 | −0.183 ± 0.119 | −0.491 ± 0.308 |
| Finite longitudinal coordinate change | −0.223 ± 0.028 | +0.034 ± 0.033 | −0.094 ± 0.129 |

The spin-only local estimate decreased on all four fresh seeds. The integration-by-parts estimate was −0.511 ± 0.261 µHa/e. Adding charge on top of spin changed the local estimate by +0.027 ± 0.038. This gives no clear reason to prefer the joint update. Across the refit arms the minimum overlap was 0.9656. A direct check on one configuration per seed and arm reproduced all 16 log weight ratios within 4.1e−14 and energy changes within 6e−18 Ha/e. See [per-seed details](lowreport.json) and [coordinate results](movereport.json).

The spin result is exploratory. Its magnitude varies sharply between two bases and several arms were tested. The coordinate response depends on step size and checkpoint. The current experiments do not establish that the amplitude refit explains the coordinate gradient. The next comparison should use additional independent training repeats and compare a spin refit alone to a spin refit plus a separately fitted longitudinal step, with new evaluation seeds. No combined gain can be inferred by adding these numbers.

## Energy estimators and uncertainty

With R = F d, D = 2L²N and g = ∇ log|ψ| in box units, use weights exp(2R). The local estimator adds −(ΔR + 2g·∇R + |∇R|²)/D to the reference energy. The integration-by-parts estimator adds |∇R|²/D. Both use the same samples. The fit minimizes a linear approximation to the reweighted reference energy plus the gradient penalty and covariance damping, with sd(R) bounded at 0.10.

Each evaluation seed has 24 chains, 16,000 warm-up proposals per chain and 400 retained configurations per chain at stride 26. Every eighth step also proposes an opposite-spin exchange. Each paired uncertainty uses the centered influence function of the difference of normalized estimates. The reported SEM takes the largest of chain and block estimates with 20, 50, 100 or 200 samples per block. For each checkpoint, then across checkpoints, we average equally and take the larger of propagated SEM and observed SEM between the two repeats. Two training repeats provide limited evidence about generalization. Weight overlap measures only concentration of weights. It does not test equilibration.

The finite coordinate trial uses ψ(T(x)), where T(x) = x + 0.01 u(x) and u is the longitudinal pair field averaged over the star of (2,1). The trial has no Jacobian prefactor. The map is invertible because the displacement Jacobian norm is bounded by 0.01 × 2π√5 < 1, using the graph Laplacian bound for pair weights of magnitude at most one. [move.py](../move.py) solves y = T(x) for each reference sample y. Writing J = ∂T/∂x, W = 1/det J and g = ∇ log|ψ(y)|, its weighted energy adds

    V(x) − V(y) + (|Jᵀg|² − |g|² − g·∇_y log W) / D

to the reference local energy. This follows by integrating the reference kinetic term against W by parts. The log determinant derivative uses a central difference in direction J⁻¹g. Checks cover the field, Jacobian, potential differences and zero-step limit. This is a separate exploratory estimator and has no official verifier score.

## Reproduction

From the neural directory, using the Python environment in the workflows, run the following. The archived replay commands only require NumPy. The original [mode](https://github.com/jjoshua2/open-problems/actions/runs/49453188280) and [low-shell](https://github.com/jjoshua2/open-problems/actions/runs/49454084831) sampling jobs store temporary artifacts. The repository keeps the fitted states, hashes and per-configuration paired series permanently. Regenerate positions and gradients for refitting in a disposable checkout to avoid overwriting the archives.

```sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=4 JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
python mode-results/replay.py
python mode-results/replay.py --low
python mode-results/replay_move.py
python check_modes.py
python square26_modes.py
# Regenerate the sample files if the Actions artifacts have expired.
for s in 771201 771202 771203 771204 771205 771206 771207 771208 771211 771212 771215 771216
do
  python sample_modes.py "$s"
  mv "samples_$s.npz" mode-results/
  python low_shells.py "$s"
done
for s in 771201 771202 771203 771204 771205 771206 771207 771208
do
  python fit_modes.py "$s"
done
python fit_modes.py
python shear.py
python low_shells.py --fit-only
python low_shells.py
python check_low.py
for s in 771211 771212 771215 771216
do
  python move.py "$s"
done
```

Monte Carlo trajectories can vary across CPUs and numerical libraries. Replay the archived series for the reported numbers. Re-run the estimators on newly generated files for an independent reproduction.
