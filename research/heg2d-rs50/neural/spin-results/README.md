# Spin-dependent coordinates in the 26-electron cell

**The displacement lowered the energy by another 0.342 ± 0.065 µHa per electron after the spin-density refit.** The sign held on all four fresh random seeds, including when deleting any single chain. The strongest evidence here concerns differences within a checkpoint. The two fitted states have distinct absolute energies.

The target is HEG2D/square_26_P_13_13_50. Each reference is a [bounded SR state](../grouped-results) with 13 electrons of each spin. The amplitude change uses the [archived spin-only refit](../mode-results) without another optimization. The coordinate change applies to the entire wave function, so it can move the nodes. The comparison does not separate the nodal contribution from the change in amplitude.

## Measurements

Each row gives the first state minus the second, in µHa per electron. Negative values favor the first state.

| Comparison | 310052 | 685120 | Equal mean |
|---|---:|---:|---:|
| Spin refit versus frozen | −0.477 ± 0.163 | −0.423 ± 0.195 | −0.450 ± 0.127 |
| Coordinates versus frozen | −0.283 ± 0.080 | −0.224 ± 0.094 | −0.253 ± 0.061 |
| Both versus frozen | −0.864 ± 0.176 | −0.720 ± 0.221 | −0.792 ± 0.141 |
| Both versus spin refit | −0.387 ± 0.086 | −0.296 ± 0.098 | −0.342 ± 0.065 |
| Both versus coordinates | −0.581 ± 0.163 | −0.496 ± 0.193 | −0.539 ± 0.126 |
| Interaction | −0.105 ± 0.017 | −0.072 ± 0.011 | −0.089 ± 0.016 |

The interaction subtracts both individual changes from the combined change. This exploratory contrast suggests the two modifications reinforce one another. The four individual increments over spin alone were −0.358, −0.417, −0.322 and −0.271. No seed was discarded.

## Construction

For fractional coordinates y, assign s = +1 to up spins and −1 to down spins. Each longitudinal field u_m averages over one representative of each ±k pair with k² = m. With c_m such representatives,

    u_m,i(y) = Σ_{j,k} s_i s_j sin(2π k·(y_i−y_j)) k/|k| / (26 c_m)
    x = X(y) = y + 0.0035 (u_1(y) − 2 u_2(y))
    φ(X(y)) = ψ_spin(y)

The spin signs make the same spatial mode act oppositely on like and unlike spins. Net displacement vanishes by pair cancellation. The construction respects periodicity, common translations, square symmetries, spin reversal and exchange within each spin. There is no Jacobian prefactor in the wave function. The displacement derivative norm is bounded by 0.0035 × 2π(1+2√2) < 0.085 using the complete-graph Laplacian bound. Thus the inverse exists and fixed-point iteration contracts. The [standalone JAX implementation](state.py) uses 16 iterations.

The [direction screen](../spin_flow.py) used the six archived seeds for each initial model. The energy slopes had opposite signs in the two lowest shells for both models. We chose a simple common ratio of −2. The [pilot](../spin_map.py) used the first 100 retained samples per chain from those seeds, testing steps 0.001, 0.002 and 0.004. Quadratic fits through zero gave minima near 0.00408 and 0.00293. We rounded their mean to 0.0035 and [froze the map and comparisons](https://github.com/jjoshua2/open-problems/commit/35ee6fb53aa8ebcfb675d319a87f09d507854d4b) before evaluating the new series. [Pilot and checksums](provenance.json)

## Estimator and checks

Put A = ∂X/∂y, g = ∇ log|ψ_spin(y)|, D = 2NL², and L = 50√(26π) bohr. The sampling density is the original frozen state squared. The unnormalized weight is det(A) times the squared amplitude ratio. The estimator adds the following to the spin-refitted local energy at y, by integration by parts in the periodic cell.

    V(X(y)) − V(y) + (|A⁻ᵀg|² − |g|² − g·∇ log det A) / D

Here V is the Ewald energy per electron. The directional derivative uses a symmetric difference. At zero displacement this reduces to the original amplitude estimator. [Independent JAX checks](https://github.com/jjoshua2/open-problems/actions/runs/49564355481) compared the direct Hessian of the inverse-map state with the forward chain rule. The maximum kinetic discrepancy was 1.75e−15 Ha/e and the correction error was 1.53e−14 Ha/e on six configurations. Exchange signs and periodicity passed. [Numerical errors](parity.json)

[New samples](https://github.com/jjoshua2/open-problems/actions/runs/49563626282) used seeds 975401 and 975402 for 310052, 975405 and 975406 for 685120. Each used 24 chains with 16,000 warm-up steps, 400 saved positions per chain at stride 26, and opposite-spin exchange proposals every eighth step. The minimum normalized weight overlap for the combined change was 0.961. Weight overlap does not establish mixing. The SEM uses the largest of chain jackknife, chain influence and block influence estimates for blocks of 20, 50, 100 and 200. We give equal weight to seeds within each model and then to models, using the larger of propagated SEM and between-repeat SEM at each stage. Only two initial models were tested. The estimates are conditional on those fits and may miss long autocorrelations.

## Reproduction

Run `python spin-results/replay.py` from the neural directory with NumPy to verify the series hashes and reproduce [summary.json](summary.json). To rerun the pilot use the original samples listed in [mode-results](../mode-results), with the pinned CPU dependencies in [requirements.txt](../../requirements.txt). Use a disposable checkout for regeneration.

```sh
export OPENBLAS_NUM_THREADS=1 NUMBA_NUM_THREADS=4 JAX_ENABLE_X64=1 JAX_PLATFORMS=cpu
for s in 771201 771202 771203 771204 771205 771206 771207 771208 771211 771212 771215 771216
do
  python spin_flow.py "$s"
  python spin_map.py "$s"
done
python spin_flow.py
for s in 975401 975402 975405 975406
do
  python sample_modes.py "$s"
  mv "samples_$s.npz" mode-results/
  python spin_map.py "$s"
done
python spin_provenance.py
python spin-results/replay.py
python check_spin_map.py
```

The pilot checks exact archive hashes. For a new run on another CPU, replace the archived sample provenance with the regenerated hashes in a separate checkout. New trajectories need not match bitwise.

## Verification scope

The [completed two-sampler result](verification) for checkpoint 685120 is −0.01980700616 ± 0.00000046353 Ha per electron. Both measurements qualified with statistical warnings. This is an entrant-side run of QMBL v1.12.

[PR #15](https://github.com/quantum-many-body-leaderboard/open-problems/pull/15) uses the earlier neural-backflow model. Its branch is unchanged. For a separate [two-sampler run](https://github.com/jjoshua2/open-problems/actions/runs/49565121718), we chose the 685120 spin refit because its initial box checkpoint had the lower earlier standalone central estimate. The two starting energies overlap within uncertainty. The choice does not establish a ranking. Use [low_spin_685120.npz](../mode-results/low_spin_685120.npz) and [state.py](state.py) together. The checkpoint alone evaluates a different wave function with the old adapter.

The entrant run pins the QMBL verifier to 922cbd9e751712b2247d7328967ea5c1f32ec582. The hosted runner denied nested user namespaces before either first attempt scored. The retry uses the verifier's documented trusted-code child process option for our checksum-pinned adapter. Maintainer scoring remains independent.
