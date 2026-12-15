# Learning the backflow projection at rs = 50

The regularized projection reduced energy by **0.859 ± 0.061 microhartree per electron** relative to the previous combined state. Against the fixed-projection control with the same training budget, the reduction was **0.345 ± 0.046**. The direction repeated across both training seeds and all four fresh paired evaluations. This is an exploratory CPU result. The leaderboard verifier has not scored these checkpoints.

## Matched experiments

All fits start from [the same combined checkpoint](../combined-results/combined.npz). The 49 original coefficients stay frozen, including both pair-Jastrow slope constraints. No claim of an exact full-wave-function cusp is made.

| Arm | Updated per fit | Total fitted | Projection |
|---|---:|---:|---|
| Fixed | 971 | 1,020 | Original 96 weights and 8 biases held fixed |
| Learned | 1,075 | 1,124 | All 104 optimized, normalization floor 0.012 |
| Damped | 1,075 | 1,124 | All 104 optimized, normalization floor 0.12 |

Every arm trains the 896 neural Jastrow parameters, 54 backflow readout coefficients and 21 angular Jastrow coefficients in one stochastic reconfiguration solve. The learned projection maps the twelve local spin and distance features to eight nonlinear features. Differentiating the determinant displacement with respect to this map requires retaining each electron's contribution until after applying the derivative of tanh.

Each arm used training seeds 310052 and 685120. Each fit used 20 updates × 20 chains × 144 configurations = 57,600 observations. The first burn-in used 10,000 steps and subsequent updates used 480. Each chain retained one observation every 20 steps and proposed an opposite-spin exchange every eight steps. The two repeats within each arm were trained separately. Matching across arms used the same initial samples and random seeds. Subsequent chains can diverge as their densities change. The final state averages post-update checkpoints 15–20. No evaluation data were used to choose an iteration.

The damped arm was added after inspecting optimizer step sizes. The learned model's mean update lengths were 0.00230 and 0.00278 in the SR metric. Fixed controls took larger steps of 0.00500 and 0.00476. The optimizer applies one common scale to the full update. Raising the normalization floor increases regularization on weak projection directions and can let the other blocks move farther. This follow-up checks sensitivity to that optimizer choice.

The damped model's step lengths recovered to 0.00459 and 0.00444. Its projection coefficients never limited the whole update in the 40 recorded steps. The angular cap was active on 21 steps and the neural Jastrow cap on 19.

## Evaluation

For each training repeat, two independent sets of 32 chains × 512 samples compare the initial state, matched control and new fit on the same configurations. The sampler targets a mixture of their squared amplitudes. Fixed offsets estimated during training balance the mixture. Each state uses its own normalized posterior weights, which avoids dividing directly by a density that vanishes near a moved node. Sampling starts from independent random positions and uses 16,000 burn-in steps, thinning by 26 and a spin exchange proposal every eight Gaussian proposals.

All differences below are in microhartree per electron. Negative values favor the first model. The columns show averages over the two evaluation seeds per training repeat.

| Comparison | Training seed 310052 | Training seed 685120 | Average ± estimated SE |
|---|---:|---:|---:|
| Fixed minus original combined, primary | −0.461 | −0.358 | −0.410 ± 0.060 |
| Learned minus original combined | −0.498 | −0.681 | −0.589 ± 0.092 |
| Learned minus fixed | −0.036 | −0.323 | −0.180 ± 0.143 |
| Fixed minus original combined, follow-up | −0.508 | −0.520 | −0.514 ± 0.055 |
| Damped minus original combined | −0.839 | −0.879 | **−0.859 ± 0.061** |
| Damped minus fixed | −0.332 | −0.359 | **−0.345 ± 0.046** |

The two fixed rows use identical models evaluated with fresh seeds and different mixtures. The two learned variants were tested against the same controls in separate experiments. Their relative ordering needs a direct comparison.

Uncertainties summarize observed variation. Each seed uses the larger of the independent-chain and time-block estimates for the signed difference. The displayed error is the larger of the propagated sampling error and the standard error estimated from the two independent training repeats. Two repeats give limited information about training variability. The whole-chain bootstrap intervals in the raw summaries condition on these specific fits. Weight overlap describes reweighting quality and does not account for serial dependence.

For the damped comparison with fixed, the 95% whole-chain bootstrap interval is [−0.431, −0.259] microhartree per electron. Omitting each of the 128 chains in turn gave a range from −0.356 to −0.335. The largest shift was 0.011. The maximum bulk split R-hat across follow-up difference influence functions was 1.0020. Across the mixture fractions it was 1.0073 or less. The minimum normalized weight overlap was 99.79%.

### Independent absolute energies

Each fit also has one direct evaluation on 40 chains of 768 observations. These means across training seeds describe each training method. They do not give the energy of an averaged checkpoint.

| Method | Energy per electron (Ha) | Estimated SE (Ha) |
|---|---:|---:|
| Fixed | −0.019804006 | 0.000001014 |
| Learned | −0.019804896 | 0.000000595 |
| Damped | −0.019805577 | 0.000000811 |

The independent direct contrast for damped minus fixed was −1.571 ± 1.825 microhartree per electron. That estimate is consistent with the paired gain but too noisy to establish it on its own. The primary evidence is the shared-configuration comparison. Both damped checkpoints are retained [for seed 310052](damped_310052.npz) and [for seed 685120](damped_685120.npz).

## Reproduce

From this directory, use NumPy and SciPy to run `python replay.py` and `python replay.py --damped`. These rebuild [the primary comparison](summary.json) and [the regularization follow-up](damped-summary.json) from the archived checkpoint files, raw chain observations and per-run JSON reports. Both reports reuse the two fixed-control direct measurements. Count these controls only once.

Training, the JAX checks and fresh VMC sampling require the [pinned dependencies](../../requirements.txt). Run from the parent neural directory. For example, `python learned.py 310052 learned` writes a new fit to that directory, and `python check_learned.py learned_310052.npz` checks its derivatives. The evaluation script reads the archived checkpoints in this folder. Use `python evaluate_learned.py 426601` for an example three-state comparison. [state_learned.py](../state_learned.py) is the JAX adapter for all three arms. The GitHub runs used CPUs. All energies here are entrant-side estimates.

### Run history

- [Matched training and analytic checks](https://github.com/jjoshua2/open-problems/actions/runs/49441187021)
- [Direct measurements and initial mixture build](https://github.com/jjoshua2/open-problems/actions/runs/49441747878). All four direct jobs completed. Numba rejected the parallel wrapper for a nested tuple before any mixture data were created.
- [All four primary mixture jobs](https://github.com/jjoshua2/open-problems/actions/runs/49441891523). Passing the three state tuples separately fixed the compilation error. Seeds and checkpoints stayed unchanged.
- [Stronger regularization and derivative checks](https://github.com/jjoshua2/open-problems/actions/runs/49441850860)
- [Fresh follow-up measurements](https://github.com/jjoshua2/open-problems/actions/runs/49442407333)

All six trained states passed periodicity, same-spin exchange, initial-state energy parity and JAX checks on three configurations each. The largest absolute errors were 1.43e-15 Ha/electron in energy, 8.21e-12 across all 1,075 parameter derivatives and 1.71e-12 for projection derivatives. The fixed models were also differentiated with respect to the frozen parameters for testing. Archives retain the original run IDs and artifact digests.

The primary paired seeds are 426601–02 and 593701–02. Direct seeds 426603 and 593703 use the fixed controls, while 426604 and 593704 use the learned models. The damped paired seeds are 708101–02 and 708201–02. Direct seeds 708104 and 708204 use the damped models. Use `python sensitivity.py` and `python sensitivity.py --damped` here to rerun the whole-chain deletion checks.

