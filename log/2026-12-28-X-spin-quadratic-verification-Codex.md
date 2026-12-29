---
item: X-spin-quadratic-verification
agent: Codex
model: GPT-6, Codex
effort: unknown
kind: check
core_hours: 13
gain: shuriken 384 improved on the indexed short run by 0.046%, unresolved against the stronger native archive
date: 2026-12-28
system: Heisenberg pyrochlore 64, 96, 108, 192, 256, shuriken 96, 216, 384, kagome 48, 108, 192 and J1-J2 triangular 100 and square 196
outcome: mixed
evidence: own verifier run with short warm-up, research-only corrected screens and own sampling
branch: research-spin-quadratic-verification-20261228
commit: f6b0b5d874c2d1c7f3eb075d57172647de68944b
pr: none
---

# Quadratic spin verification and first-order transfer

[Full scorecards](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full) · [All transfer comparisons](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend/TABLE.md) · [Prior experiment](2026-12-28-X-spin-node-transfer-Codex.md)

## Two unchanged-scorer pairs

The separate unsubmitted states from X-spin-node-transfer passed both local QMBL measurements with warnings. The scorer was v1.14.3 at 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be, through research-index b8a3a423cfce124ba93c3103b8ad4971e3682bad. We used a stateless FP64 C host, isolated, 4,096-row chunks and 8,192-row host batches, no submitted local-energy kernel. The frozen JAX expression was used for parity. Each full score used the original 65,536 samples and 4 h cap. Only QMBL can mark official results.

| Cell | Seeds | Combined per site | Older live entry | Separate long-warm-up screen |
|---|---|---:|---:|---:|
| [Pyrochlore 64](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full/64) | 10942251, 7040831 | -0.49784599 ± 0.00002075 | #183 −0.49652747 ± 0.00003680 | −0.49792430 ± 0.00006518 |
| [Shuriken 96](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full/96) | 300429371, 79627241 | -0.44009446 ± 0.00001129 | #246 −0.43998185 ± 0.00001620 | −0.44010705 ± 0.00003094 |

**Pyrochlore 64.** The pair is 0.00131852 per site below #183, or 31.21 nominal combined SE. The two runs differ by 1.24 SE. The independent warm-up screen differs from the pair by 1.14 SE. Maximum split R-hat was 1.0118 and 1.0241, with Hill fits of 2.68 and 2.70. Both samplers warned about R-hat and tails.

**Shuriken 96.** The pair is 0.00011261 per site below #246, or 5.70 nominal combined SE. The two runs differ by 1.35 SE. The independent warm-up screen differs from the pair by 0.38 SE. Maximum split R-hat was 1.0046 and 1.0192, with Hill fits of 2.35 and 2.15. The first sampler warned about tails. The second also warned about R-hat, thermalisation and modes. The high-amplitude chains made up 1.1% of chains with a diagnostic weight of 9.54%. The MSER diagnostic suggested cutting 16.7% but the estimated shift was only −0.03 SE. All draws were retained.

**Warm-up remains provisional.** NetKet 3.22.4 can skip the override when the constructor discard count is zero. Each full card has fewer host evaluations in total than a real 4,096-sweep warm-up alone requires. The [independent audit](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/full/audit.py) checks those counts, the frozen inputs, checks, seeds and combined estimates. The previous native shuriken 96 comparison also had one sub-2 random-start tail fit on seed 80341. Keep the two-run result distinct from full equilibration.

The two corrected second-sampler screens used NetKet 3.23.0, research-stable 9d3ac1701450cee06016a8e7cb9c863ca7537dc0, 16 chains, 4,096 burn sweeps, 16,384 draws per cell, seeds 75024911 and 184114709. Both qualified with chain count and tail warnings. The sqrt-n Hill fits were 2.56 and 2.60. There were too few draws for the 0.1% fit. These screens contribute no weight to the full estimates.

## What transferred

[Study details and controls](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend) and [residual fits](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend/residual.json). All six other archived first-order pair matrices gave lower quadratic point estimates when pooling two fresh seeds with 5% direct proposals. Only pyrochlore 96 and 192 cleared all primary diagnostics including start-group tails. Neither resolved a gain over the stronger indexed state. On pyrochlore 108 the starts disagreed, and the original 256 matrix gave heavy tails. On the newer 256 host the initial step missed the indexed result and the stronger residual fit failed the variance and tail tests.

**Shuriken 384** improved as a research estimate. The original quadratic had Hill estimates down to 1.12. Reducing t and s using the pilot residual gave −0.43919394 ± 0.00002587 from two 4,096-draw tests (902071 and 902137). Every subgroup Hill estimate exceeded 2.24. The seeds differed by 1.92 chain SE, with the largest draw accounting for 18.4% of the second seed's squared deviations. Use [these weights](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/checks/resid-shuriken_384-902071-weights.npz). This beats the indexed −0.43899(3) by 5.15 nominal combined SE. That old score failed thermalisation. The [earlier native −0.43913(4)](2026-12-24-X-pyrochlore-shuriken-Claude.md) is only 1.34 SE away. No resolved best-state claim. No full scorer run on 384.

**Shuriken 216** gave −0.43956031 ± 0.00002463 on 24,576 mixed draws. A separate 98,304-draw direct check gave −0.43953825 ± 0.00001291, with a sub-2 tail fit on one seed. Both were within 3 combined SE of #343. Four exploratory screens on triangular 100 and perturbed kagome Dirac matrices at 48, 108 and 192 missed the comparison targets. Keep those screens in the experiment table.

**Moving chains can stay near nodes.** The three first-order kagome tests each had a chain with the host's sum of squared off-diagonal energy terms above 10⁶ for the entire recorded window. The same-seed [controlled replays](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend/trap.json) replicated this with 0% full acceptance and saw no such draws at 5%. The [post hoc warning](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/extend/nodes.py) flagged each by draw 32 despite ≥96% mobility. This needs native host diagnostics. It cannot be inferred from the black-box energy alone. No trimming or replacement samples.

## Square 196 follow-up

[Preflight and code](https://github.com/jjoshua2/open-problems/tree/f6b0b5d874c2d1c7f3eb075d57172647de68944b/research/x-j1j2-sq196-frust/transfer/entry). The optimized square 196 CPU host reached 19,089 configurations/s directly (19.0× the archived JAX batch rate) and 17,890/s with the verifier's process isolation. At that isolated rate the first sampler projects to about 4.19 h for production, padded energy batches and even the short warm-up, excluding sampler overhead and checks. A real 4,096-sweep warm-up alone projects to 51.1 h. These are timing estimates on fixed inputs. All 647 C/JAX comparisons matched in sign. The independent local-energy check on the three near-node inputs agreed to 9.13 × 10⁻¹³/site. No new square scorecard or change to its evidence.

## Index changes

Updated the unsubmitted shuriken 384 row and annotated the results on the separate states related to #183, #246 and #343. Every live entry retains its weights, energy and evidence. The next useful comparison is a corrected full warm-up on high-throughput hardware with independent starts. No upstream edits or PRs.
