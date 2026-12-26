# A length-only allocation of spin multiplets

## Rule

The one-bohr [200-target profile](../hchain-320/b200/caps.csv) roughly follows the shape of a sine wave after squaring the ranks. Use this observation as an empirical ansatz. For a chain of length N, cut i and total squared-rank allowance B, assign

$$
r_i = \left\lfloor c\sqrt{\sin(\pi i/N)}\right\rfloor,
\qquad
\sum_{i=1}^{N-1}r_i^2\le B.
$$

Without clipping or integer rounding, summing the geometric series for the complex exponentials gives $\sum_i \sin(\pi i/N)=\cot(\pi/(2N))$. Thus $c=\sqrt{B\tan(\pi/(2N))}$. The rule puts more multiplets near the center. It needs no estimate of the local Schmidt spectrum. There is no derivation here of a universal shape for the wavefunction.

The [standalone implementation](sine_budget.py) treats c as a multiple of 0.001. It finds the largest feasible multiple by a monotone search on the squared sum. A saturated schedule needs no scale. Allow at least one multiplet on every cut. For $j=\min(i,N-i)$ the smaller side has at most $\binom{2j+1}{j}$ independent multiplets. One can count them by counting exactly one representative of each spin multiplet, using the sectors with equal up and down populations and those with one extra up electron. Summing $\binom{j}{k}^2+\binom{j}{k}\binom{j}{k+1}$ over k gives that limit. It starts at 3, 10, 35, 126. Keep the outer two requests on each end at their physical limits for the length-only comparisons. Use an optional peak cap on every cut. Reject infeasible budgets.

The 200-target runs spend up to 97% of the sum of squared flat ranks after physical clipping. This fraction was inherited from earlier experiments. It is a planning proxy. A tensor's cost also depends on its charge and spin sectors and the ranks on both sides of it. Measure the resulting storage and peak directly. For example, with the repository checkout in this directory, try

```sh
python sine_budget.py 70 200
python sine_budget.py 102 200
python sine_budget.py 102 320 --percent 90 --peak 320
python test_budget.py
```

The third command is an example of constraining the maximum. Its energy has not been measured. The [tests](test_budget.py) check the budget, symmetry, cap and next scale on 288 combinations, plus the exact three sine schedules used in this study.

## Transfer checks

- F is flat. On the 1.4 and 1.8 bohr tests request 200 at every cut.
- A uses the [A200 allocation](../hchain-320/b200/caps.csv) obtained by compressing H102 at one bohr. Interpolate its requests at the same fractional position along each new chain and scale the whole profile on the 0.001 grid. Use the same end rule as S.
- S uses the sine profile above. Its shape is independent of the target spacing and the data in the initial state. A starting wavefunction is still needed for the sweep.

| Length | A multiplier | S multiplier | Squared-rank allowance | A requests, squared sum | S requests, squared sum |
|---:|---:|---:|---:|---:|---:|
| 70 | 0.983 | 233.999 | 2,400,187 | 2,396,897 | 2,400,069 |
| 102 | 0.999 | 237.999 | 3,641,787 | 3,610,440 | 3,641,555 |

The scale need not be smooth in the budget. Crossing an integer threshold can add multiple ranks at once. In H102 the unscaled A200 profile derived from the actual P256 layout slightly exceeds the new budget based on independent physical ranks, so the predeclared procedure scales it to 0.999.

H70 at 1.8 reuses exactly the H70 requests from 1.4. The primary test and additional-spacing test are recorded in [PLAN.md](PLAN.md) and [EXTRA.md](EXTRA.md).

## High-budget boundary convention

For the exploratory S320 sweep use 97% of the **stored** P320 squared sum and retain the actual outer two requests at each end, as in [G320](../hchain-320/transfer/transfer.csv). The [plan](SINE320.md) also calls for clipping the four outer cuts per end to the physical capacities. These two instructions conflict on the last two cuts because P320 stores redundant states there. Our [schedule](one/caps.csv) keeps the explicit P320 overrides (26 and 10 instead of 10 and 3) and physically clips the remaining ranks. Both conventions produce exactly the same multiplier, **379.579**, and agree on the other 99 cuts. This arm tests the length-only shape given a budget set from P320.

All energy comparisons are within one Hamiltonian and use the normalized expectation of saved tensors. A smaller total projected count can still require a larger peak and more computation. Differences between S and A also reflect their different discrete ranks and actual sizes.
