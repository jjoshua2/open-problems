# Star14 on the balanced 14-electron cube

Follow-up to Q-02, research-index 1e7950bd2. Test the frozen star14_30 state from [shells](../shells/README.md) against the exact same instance and against the frozen predecessor [#52](https://github.com/quantum-many-body-leaderboard/open-problems/pull/52). Both have seven up and seven down, periodic boundary conditions at Gamma and density radius 30 bohr. Keep every measurement and failed check. No changes to the predecessor. Energies here are in µHa per electron.

## Checks

1. Compare an [independent calculation](reference14.md) with the exported function. Image sums are regrouped by electron. The first two broad star features already are the two charge moments by inclusion-exclusion. On the reduced cube only two images along any direction can enter since both cutoffs are less than the box length. Use a real log1p expression for asinh. These changes leave all 248 stored numbers untouched.
2. Run disjoint [two-sided paired tests](paired14.md) A and B with compressed and dispersed starts. Pilot is excluded. This contrast is measured on our own sampler. The historical Q-04 number on #52 used an accelerated evaluator. It is not a standard verification pair.
3. Use two separate full sampler pairs with logpsi checks, following [the index](https://github.com/jjoshua2/open-problems/blob/83200af54/VERIFICATION.md). Research seeds 520230101 and 520230102. Unchanged upstream rehearsal seeds 520230201 and 520230202. Use a new directory for each attempt. Both must use the frozen checkpoint 0777049c362fc3a17d795402c34f347e6fba4c6be3f38002aa9a1ff466db1fa0. Preserve failed attempts. A failure of execution before sampling can be fixed with the original seeds.

The upstream record test is against the current listed variational energy with uncertainty. The much smaller improvement against #52 is a separate comparison, requiring support from independent paired tests. Only QMBL can certify official status. Any eligible new entry goes on its own branch and PR.
