# Can a smaller hydrogen chain calculation tell us where to spend multiplets?

**A simple length-only rule worked in all three 200-target checks.** Give cut i of an open N-atom chain a rank proportional to $\sqrt{\sin(\pi i/N)}$. It spends most of the budget on central bonds. The rule beat a flat sweep on energy and total projected storage on H70 and H102 at 1.4 bohr, then did so again on H70 at 1.8 bohr. It needs more peak rank. The evidence comes from three finite STO-6G calculations, including only one chain at the new spacing.

[Formula and implementation](METHOD.md) · [Rank planner](sine_budget.py) · [Exact comparison values](transfers.csv) · [One-bohr study](one.csv) · [Replay and archives](REPLAY.md)

![Measured multiplet ranks across three hydrogen chains and the energy and storage changes from two adaptive schedules](shape.svg)

## What transferred

All three arms on each cell got the same initial tensors and one backward two-site sweep of identical settings. F asks for 200 multiplets at every cut. A uses a scaled interpolation of the [200-target profile](../hchain-320/b200/caps.csv) learned from H102 at one bohr. S uses only the chain length and planning budget to set its shape. The donor inspired the formula. No target spectrum or target energy was used to set either profile. Both adaptive schedules aimed to use at most 97% of F's squared-rank sum after physical clipping at the ends.

The [original plan](https://github.com/jjoshua2/open-problems/blob/27825a49539716c1122d84d4c269c461e4b1db63/research/hchain-profile-transfer/PLAN.md) was fixed before starting the 1.4-bohr tests. The [additional spacing](https://github.com/jjoshua2/open-problems/blob/549ef5015a98cad9b9dbe17e2e11c7619e8fc10f/research/hchain-profile-transfer/EXTRA.md) was selected after seeing some initial 1.4-bohr training results. Its requests were copied unchanged from H70 at 1.4 bohr. Both adaptive arms passed the energy and projected-storage test separately on each cell.

| Cell | Peak F / A / S | A gain vs F | S gain vs F | A saved | S saved |
|---|---:|---:|---:|---:|---:|
| [H70 at 1.4](70/score.log) | 200 / 230 / 233 | 0.019078 | 0.019522 | 1.45% | 1.45% |
| [H102 at 1.4](102/score.log) | 200 / 234 / 237 | 0.048562 | 0.050738 | 2.71% | 2.05% |
| [H70 at 1.8](70-r18/score.log) | 200 / 230 / 233 | 0.003799 | 0.003794 | 0.78% | 0.49% |

Gains are energy reductions in µHa per atom. Saved is the reduction in projected coefficients relative to F. These counts include explicit zeros in dense spin-projected blocks. The [full table](transfers.csv) includes reduced tensor bytes. Higher peak rank can cost time or memory. Neither the squared-rank proxy nor projected storage alone measures those costs.

- **At 1.4 bohr**, S also improves on the already polished [earlier states](../hchain-transfer-14/README.md) by 0.017852 and 0.045838 µHa per atom, respectively. The extra flat sweep alone slightly worsened both, a loss of 0.001670 and 0.004900. Using only the comparison with F would overstate the improvement over the prior states.
- **At 1.8 bohr**, A narrowly edges S. The gap is only 0.00000430 µHa per atom. The intermediate training minima in [A](70-r18/A.log) and [S](70-r18/S.log) rank them in the opposite order. The [common warm start](70-r18/start.log) had already reached the flat sweep's energy within 0.000001 µHa per atom. Switching the 70-atom spacing reduced the benefit of allocating rank toward the center by a factor of about five. This is a useful limit on predicting the size of the energy gain from the geometry of the profile alone.
- **The two shapes are close.** On these three comparisons S recovered 102.3%, 104.5% and 99.89% of A's gains. S also used more projected coefficients than A in each case. Different actual sizes and one trajectory per arm make a universal ranking unjustified.

## A higher-budget test at one bohr

**The best stored energy in the [original comparison](../hchain-320/ALLOCATION.md) improved again.** One tight forward single-site sweep on G320 gave [HG320](one/HG320.log), **−34.774079324435405 Ha** or **−0.3409223463179942 Ha per atom**. This gains 0.001690 µHa per atom over G320, 0.029707 over P320 and 0.188323 over P256. The spin-projected count stays at 12,921,979, 1.49% below P320. The peak stays at **375**.

| State | Peak | Projected coefficients | Total Ha | Gain vs P320, µHa/atom |
|---|---:|---:|---:|---:|
| P320, starting state | 320 | 13,117,154 | −34.774076294300 | 0 |
| U320, flat | 320 | 13,108,637 | −34.774076017421 | −0.002715 |
| G320, learned | 375 | 12,921,979 | −34.774079152024 | 0.028017 |
| S320, sine | 379 | 12,920,839 | −34.774079195587 | 0.028444 |
| HU320, polished flat | 320 | 13,108,637 | −34.774076292801 | −0.000015 |
| HG320, polished learned | 375 | 12,921,979 | −34.774079324435 | 0.029707 |

With a **strict 320 limit**, P320 still wins. A matching tight sweep on U320 recovered 0.002700 µHa per atom, leaving [HU320](one/HU320.log) only 0.00001470 above P320. HG320 improves on that matched control by 0.029722. The extra loose sweep followed by tight optimization did very little for the flat schedule.

For the [exploratory sine test](https://github.com/jjoshua2/open-problems/blob/29236329969494e9d268e014c2ddd6fc2b9e2dd6/research/hchain-profile-transfer/SINE320.md), compare [S320](one/S320.log) to U320 and G320 before any extra single-site sweep. The sine shape beat the flat sweep by 0.031158 µHa per atom and the learned schedule by 0.000427. It used 1,140 fewer projected coefficients than the learned schedule (0.009%), but 20,736 more bytes in the reduced spin tensors and four more multiplets at peak. This is the closest storage match of the four cells. See the [boundary convention](METHOD.md#high-budget-boundary-convention) for the final two rank requests.

## What the numbers establish

All energy tables use the total normalized expectation on stored block2 singlets with a 1e−17 MPO and 1e−13 integral threshold, including nuclear repulsion. Training the two-site sweeps used 1e−9 and 1e−11. The logs preserve the training diagnostics. These calculations are **research only**. They have finite-rank, optimization and Hamiltonian errors. They supply no exact ground-state energy, sampled uncertainty or official score.

Tightening both operator thresholds tenfold with the tensors held fixed changed the [gain from polishing G320](one/precision-HG320.log) by 4.53 × 10⁻⁹ µHa per atom. The [repeat at 1.8 bohr](70-r18/repeat.log) moved the A versus S gap from 0.000004304 to 0.000004308 µHa per atom. This checks sensitivity to the operator approximation. It does not bound the optimization error. Treat the schedules as effectively tied there.

The [reloaded HG320 state](one/reload-HG320.log) agreed with the original within 10⁻¹³ Ha total. In an [additional JAX audit](one/audit-HG320.json), all 3,077 fixed configurations matched NumPy signs and zero masks, with maximum relative error below 3.83 × 10⁻¹² for nonzeros. These included 512 direct draws, 512 single hops, 2,048 uniform balanced inputs and five boundary cases.

The per-state JSON files record the actual 69 or 101 ranks, projected coefficients, tensor bytes, norm, total spin and direct sampling checks. Each profile here used 1,024 draws at seed 1947 with reverse probability checks. These complement the prior [signed amplitude tests](../hchain-320/EXACT.md). Earlier audits used different checkpoints. The [scorer startup and cost limitations](../hchain-p200-support/SCORER.md) remain. No competition entries were changed.

## Saved checkpoints

[Replay and verify](REPLAY.md) the following states from the archived block2 tensors. The split archives must be joined before extraction.

| State | Checksum manifest | Archive |
|---|---|---|
| H70 at 1.4, S | [SHA-256](70/S.sha256) | [S](70/S.tar.xz) |
| H102 at 1.4, S | [SHA-256](102/S.sha256) | [part 0](102/S.tar.xz.part0) · [part 1](102/S.tar.xz.part1) |
| H70 at 1.8, A | [SHA-256](70-r18/A.sha256) | [A](70-r18/A.tar.xz) |
| H102 at 1.0, HG320 | [SHA-256](one/HG320.sha256) | [part 0](one/HG320.tar.xz.part0) · [part 1](one/HG320.tar.xz.part1) · [part 2](one/HG320.tar.xz.part2) |
