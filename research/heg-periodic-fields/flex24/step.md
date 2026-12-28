# Full step on fresh trajectories

Exploratory after the A5 comparisons (and A6 fluid twist 10). The damped angular solve gives unscaled standard deviations .1661 and .1318 for fluid and crystal, so the initial trust radius reduced those directions to .48175 and .60704 of their fitted values. The A5 gains are close to the preliminary quadratic prediction. Take **one** further candidate in each family, the full damped solution with no trust shrinkage and a doubled cap. Keep the smaller candidate as a control. No refit on A5–8. No use of fresh results for selection in this comparison.

With v and c from [the cubic fit](angular.md), α its stored rate, u = (v·O − c)/α, the log increments are

* Small, J = .45 tanh(αu/.45)
* Full, J = .90 tanh(u/.90).

Both are smooth bounded translation-invariant spin scalars. The parent is still Flex. For the full solution the same quadratic predictor gives 2b − price, about **3.7955** and **2.4157** µHa/e saved on G and C. The cap, curvature and finite metric can move this prediction. The operative comparison is the absolute final twist average. Sign convention is always G minus C.

## Independent tests

Sample Full on the original 128/31 triangular torus with the same final twists and all spins up. Take two independent sets of both phases and twists. Use 12 paths per job, 4,096 discarded and 4,096 retained transitions per path. Repeat 0 samples Full directly and repeat 1 uses a gradient guide. If time permits repeat both with disjoint streams 2 and 3. No trimming. Report each sampler, each twist and equal averages. Repeat pairs share the locked fits and otherwise have independent streams. Analyze before any new fits. Use the ordinary local energy of Full as primary on these trajectories. Require a gap beyond three chain and largest block errors, same signs by twist and sampler and sound diagnostics to support a finite-cell advantage. Require positive gains over Flex and Small by three chain and largest block errors in separate sampler checks before claiming an improvement. Retain any disagreements between direct Laplacians, the integration by parts identity and the two samplers. The result is conditional on these trials. It cannot identify a thermodynamic phase.

Use a tapered Flex drift in a volume-preserving reversible proposal and a symmetric Gaussian proposal, each with a Metropolis test for the actual target. The proposal need not differentiate J. In the guide the multiplier of Full squared is 1 + |∇log|Flex||²/(3N). Use the same **parent** gradient at each anchor in the [conditional signed weight](../motion/crystalguide.md). All anchors share J. On the direct arm set the guide term to zero. The two projection endpoints share the same increment, gradient and trace. With left and right parent gradients l and r, add

    −K [ΔJ + (l+r)·∇J + |∇J|²]

to their average kinetic energy. In the fluid take both equal to the pinned gradient. Also measure the energy via the integration by parts formula using the same Full draws and parent local energy plus K|∇J|². Recover the Flex and Small energies by multiplying the signed weight by exp(−2J_full) and exp(2J_small−2J_full), respectively. The two gain columns using the gradient price instead of the Full trace share draws with the primary contrasts. Inspect their paired differences. The independent energy tests use new draws in both directions from the earlier measurements.
