# Formulas from the record book

The 8,619 published energies behind QMBL's 1,868 problems, used as one data set. The scripts look for rules that connect cells, test each rule on values held back from the fit, and turn the rules into a target energy for every open problem they reach.

- **`targets.csv`**: one row per open problem with a target. `best_energy` is the lowest energy that is listed or ours. `target` is the estimated exact energy, with the rule behind it. `room` is the difference. Energies are per electron, per atom or per site. Spin models use S·S.
- **`exact.csv`**: open problems whose exact energy is now known, with the method.
- **The coverage map** (what is understood, what is open, where to go next) is a document in the project: "Coverage map of the open quantum problems".

## Rules, tests and scripts

| Rule | Test on held-back values | Scripts |
|---|---|---|
| Size of a gas cell: bulk energy + smooth shift (exchange and RPA) + λ × free-electron shell term, λ = m/m\* | One cell left out in turn, 33 published series: typical miss 14% of guessing by the mean. Fails in 4 | `heg.py`, `rpa.py`, `smooth.py`, `series.py`, `lam.py`, `holdout.py` |
| Better states have a smaller λ. The gain of a trained state is linear in the shell term | 3D cubes at rs 5: each of 4 cells predicted from the other 3 within 10 µHa/e. The slope is 0.121(11) at rs 5 and 0.235(21) at rs 10, and a smooth 1/N term doesn't remove it. The trained states have a three-body factor without an upper limit and are being refitted with one | `mass.py`, `samegain.py`, `mass2.py`, `mass5.py`, `bulkcheck.py`, `mass3.py` |
| The same without a size correction: one cell, two boundary conditions, λ = energy difference / free-electron difference | 20+20 electrons. rs 5: 1.116(8) for the plain state, 1.074(13) with backflow, 1.035(20) projected (fixed node). rs 10: 1.127(10), 1.087(21), 1.020(26). The projected state confirms the drop. Backflow alone lowers λ by only 0.04(2), less than the 0.12 and 0.23 forecast, and at rs 10 it misses the two standard errors asked for in advance | `fcc/two_boundaries.sh`, `fcc/two_boundaries.py`, `fcc/heg3d.cpp`, `fcc/backflow_twist.cpp` |
| The same at rs 30, forecast written before the runs | 20+20 electrons: 1.25(4) plain, 0.87(7) projected, a drop of 0.37(8). So projection lowers λ at all three densities, and an earlier size fit on two cells that gave 1.43 for fixed node was wrong. 20+0 electrons (all spins alike): 1.45(2) plain, 1.32(6) projected. The drop there, 0.13(6), is below the 0.2 to 0.5 forecast | same files |
| Electrons are lighter when all spins point the same way | rs 30, projected states, 1/λ: 0.76 ± 0.03 for 20+0 electrons, 1.14 ± 0.09 for 20+20, in units of the bare mass. Known pattern: 2D experiments (arXiv:0807.1327) and a 3D calculation (arXiv:2105.09139). One small cell, so the pattern is safer than the numbers | same files |
| The listed fixed-node energies of the 3D fcc fluids behave like averages over boundary conditions, not like the Gamma values they are listed as (the paper's table captions say "Non-TA", and QMBL has a note from the authors that says Gamma) | Shell factor of the listed rows: fixed node -0.1 to 0.3, variational rows of the same tables about 1 (unpolarized) and 2 to 3 (polarized). Scatter around a line in 1/N at rs 30, unpolarized: 26 uHa/e for the variational rows, 0.4 for the fixed-node rows. Own fixed-node runs at Gamma: 5 of 5 cells moved the predicted way. Without any formula, step from 130 to 178 electrons in uHa/e: variational 67.5(0.8) listed and 70.1(3.0) own, fixed node 13.6(0.5) listed and 81.8(3.6) own | `lam.py`, `fluid_rows.py`, `twist_check.py`, `gamma_targets.py`, `fcc/heg3d.cpp`, `fcc/gamma_jumps.py` with `fcc/gamma_runs.csv` |
| New Gamma-point states confirm that those rows are averages, and weigh the electron | 18 states of 130, 137 and 178 electrons at rs 30 to 100, made by another agent (Q-15 of the hub) after the targets. All 18 lie above the targets, by 5 to 21 uHa/e. Four numbers describe them within 1.0 (largest 1.9; each left out in turn: 1.3 and 3.6): listed fixed-node energy + 0.22% of the correlation energy at rs 60 (0.08% at rs 30, 0.32% at rs 100, the same for both spin cases) + lambda x shell term, with lambda 0.69(7) for the balanced gas and 1.57(21) with all spins alike. If the listed rows were Gamma values, lambda would be 0, and the misses grow to 2.8 (largest 8.8). So the electron is about twice as heavy in the balanced gas as with all spins alike, as in the two-boundary test. Forecasts for 36 more closed-shell cells are in `fluid_forecasts.csv` | `fluid_states.py`, `fluid_states_3d.csv` |
| 2D gas: the size shift needs no fitted number | 60 published energies averaged over boundary conditions (arXiv:2405.00425, rs 5 to 40, 55 to 302 electrons), one bulk energy per density and spin. All spins alike: typical miss 5 uHa/e, and a free factor on the shift comes out as 0.95(5). Balanced: the factor comes out as 1.40(4), which theory rules out. A local field taken from the gas's own kinetic and potential energy (exact at small q) changes the shift by at most 1.2% (balanced, 26 electrons and more) and 2.5% (all alike, 57 and more), even when scaled until the bulk correlation energy is right | `averaged_2d.py`, `averaged_2d.csv`, `smooth_field.py` |
| So the balanced energies of that 2024 study look too low at rs 10 and 20 | Own fixed-node energies give a bulk energy about 125 (rs 10) and 69 uHa/e (rs 20) higher, 5 at rs 30. The 2009 study (arXiv:1002.2122) lies 40, 15 and 7 above ours, as expected from plainer zeros. A neural-network state of 56 electrons at rs 20 (arXiv:2405.19397), -46370(20), also misses the 2024 value of about -46425. The paper's own main table and supplement differ by 0.5 mHa at 146 electrons | `fixed_node_2d.csv`, `gas2d.py`, `fn2d/` |
| 2D gas, balanced: the shell term is much weaker at low density than at high density | lambda from fixed-node energies: 1.07(1) at rs 1, 0.63(11) at rs 10, 0.5(4) at rs 20, 0.2(2) at rs 30. The drop from rs 1 to 10 is clear, a further one is not proven. With all spins alike it is larger than 1: between 1.29 and 1.59 at rs 5, 1.32 and 1.84 at rs 10, at least 1.41 at rs 20 and 1.65 at rs 30 (brackets from upper bounds). Known in outline: published masses do the same up to rs 10 (arXiv:1208.6317) | `gas2d.py`, `fixed_node_2d.csv` |
| Zeros carried from 26 electrons are almost as good as trained ones | Control at 26 electrons without the three amplitudes that can't be carried: 11(3) uHa/e lost at rs 20, 12(9) at rs 10. What the trained states miss at fixed zeros is much more: 83 and about 150. Zeros trained at 42 or 58 electrons were not tested | `fn2d/run.py`, `fn2d/carry.py`, `fn2d/runs.csv` |
| Refitted 2D states all stop at about the same share of the correlation energy above the fixed-node level | Ten states refitted at their own size (rs 5 to 30, 37 to 114 electrons, balanced and all alike): 0.39% left, spread 0.11%. Each left out in turn: nine of ten forecast within 25 uHa/e. One more state (113 electrons, all alike, rs 10), whose energy was read only after the forecast was written: forecast -84570(14), found -84579(2). So refits have a floor, and going below it takes new terms in the positive factor: the own-energy factor leaves 0.12% (26 electrons) and about 0.1% (21, all alike) at rs 30. Forecasts for the cells without a refit are in `refit_forecasts.csv` | `refit_rule.py` |
| Small dense cells: E = E_HF + E2 + rs E3 + ..., both exact, joined to one fixed-node energy at rs 1 | New states of another thread, not used in the curve, lie 0.5 to 5.5 mHa above it for 18, 26 and 42 electrons at rs 0.1 and 0.5 (one 0.2 below). The published AFQMC energies are up to 10 mHa above it | `dense_2d.py` |
| Open-edge square magnets: five terms in 1/L | One size left out in turn: 0.8σ. Own simulation of 30x30, done after the forecast: -0.655460(11) against -0.6554657 | `open_square.py`, `sse/sse.cpp`, `sse/fitse.py` |
| Exact energy is concave in every linear coupling | Named the softest 6x48 cells at U = 12 from listed rows alone: 0.0080 and 0.0060 t per site at t' = -0.1 and 0.05, and new states gained 0.0073 and 0.0061. Also flagged the 4x4 Hubbard rows labelled U = 3.5981 (the energies are those of U = 3.5938, checked by exact diagonalization; QMBL knows and ruled to keep the labels) | `audit.py`, `audit2.py`, `ed4.py` |
| Crossing: the line through (variational, fixed-node) energies of two guide states meets the diagonal at the exact energy | 26-site t-J cells: 10 times closer than fixed node. Fails on 48-site kagome | `cross.py`, `fnfrac.py`, `fnpairs.py` |
| Phase test: a gap between two states that survives projection means two phases | t-J pairing states: gap and errors shrink alike (0.97). Hubbard stripes: 77% to 91% of the gap survives | `fnfrac.py`, `fnpairs.py` |
| Gas error = variance / (c × plasma frequency) | c ≈ 1.4 (1.1 to 1.7) for plain states, 54 to 274 electrons, rs 10 to 80 | `var_gas.py`, `var_rule.py` |
| A published extrapolation to zero variance is worth about 0.3 of the gap it closes | Where the exact answer is known: 23 values from 8 papers remove a median 86% of the state's error, one in ten keeps 80% of it, 11 lie below the exact energy, and 6 are within two of their own error bars. Checked on four kagome tori that were not used: with the printed errors their energies per site scatter by chi² 60 for 3, with 0.3 of the gap by 7. For DMRG extrapolations (8 values) use 0.5 | `extrap.py`, used by `targets.py` |
| Hydrogen chains: e + a/N + b/N² in length | Fitted on 10, 30 and 50 atoms: 12 atoms within 1e-6 Ha/atom, 22, 70 and 102 atoms within 9e-5. One listed value fails by 37e-5 (102 atoms, 1.4 bohr): it equals the listed 70-atom energy per atom times 102, to every digit | `hlaw.py` |
| Hydrogen chains: what a larger basis adds per atom doesn't depend on length | 30 and 50 atoms: within 33e-5 Ha/atom from 1.6 bohr up. Fails below | `hlaw2.py` |
| Hydrogen chains: the fixed-node error per atom doesn't depend on length | 30 and 50 atoms, 1.2 to 2.8 bohr: within 24e-5 Ha/atom | `hlaw3.py`, `hchain_targets.py` |

Shared helpers: `load.py`, `groups.py`, `ours.py`, `partial.py`, `hub_shell.py`, `concave.py`. `show.py <name>` prints every row of a problem.

`copies.py` looks for rows that repeat another problem's energy per particle to every digit. The 102-atom value above is the only clear one.

`dots/two_electron_dots.py` solves the seven open two-electron quantum dots by two independent methods that agree to 1e-10.

`qmbl-reports/` holds the four reports for QMBL that come out of this: the seven dots, the 3D fluid rows, the 102-atom chain and the 58-electron 2D rows from 1989.

## Limits

- "Size law" targets assume that the best state of a family is exact, so they understate the room. After the table was made, other work improved 12 of its cells: 7 passed their target, 5 closed 44% to 92% of the gap.
- The curvature rule proves weighted sums over neighbouring cells. The split between cells is the smallest set of corrections, not a proof.
- "Fixed-node level" targets of the 2D gas are energies that projection reaches with zeros we have, or the size formula through such energies. The formula misses three fixed-node energies per density by up to 24 uHa/e at rs 10, 20 at rs 20 and 4 at rs 30. The exact energy lies lower still.
- The gas size formula is not used below 54 electrons in 3D at rs 5 and denser, or in 2D below rs 1.
- Check of the simulation on a cell with a known answer: 11x11 Ising, open edges, h = 3 gives -3.172137(22) against -3.172111 (`sse/sse ising 11 11 O 3 30 2000 120000 100 <seed>`, seeds 35 to 38, read with `sse/fitse.py`). At 20x20 the same code gives -3.181896(16). The listed DMRG value there, -3.18197(2), lies 2.8 combined standard errors lower, and that is unsettled.
- Energies from our own stochastic simulations are answers to compare with, not entries: QMBL's rules accept unpublished exact values only from deterministic methods.

## Run it

```
mkdir -p data
curl -s https://qmbl.org/api/qmbl.json -o data/qmbl.json          # every published row, about 45 MB
# data/progress_hub.csv: data/progress.csv of the research-index branch (this version: commit c154d7d)
# data/RESULTS.md: RESULTS.md of the research-index branch
python3 merge_progress.py     # adds the newer states of newer.csv
python3 flat.py && python3 heg_table.py && python3 fsc.py && python3 fsc2.py
python3 cells_csv.py && python3 room.py && python3 gamma_targets.py
python3 size_rule.py > data/size_rule.txt && python3 audit2.py > data/audit2.txt
python3 averaged_2d.py        # published averaged 2D energies against theory
python3 smooth_field.py       # how far the 2D size shift can be trusted
python3 gas2d.py && python3 dense_2d.py    # 2D gas targets, used by targets.py
python3 targets.py            # writes data/targets.csv
python3 refit_rule.py         # what a refit leaves, and forecasts for cells without one
python3 coverage.py           # near / soft / far / no target, by family
python3 fluid_rows.py         # are the fcc fluid rows Gamma values?
python3 fcc/gamma_jumps.py    # the same from steps between sizes, own runs against the list
python3 fluid_states.py       # the same from new states of another agent, and forecasts for the next ones
# fn2d/run.py: fixed-node energies of the 2D gas. Its header says which engine and states it needs. About 2 minutes per row of fn2d/runs.csv
g++ -O3 -march=native -o sse/sse sse/sse.cpp && bash sse/run.sh    # about 45 minutes on 4 cores
python3 sse/results.py        # collects the simulations into sse/results.csv, which targets.py and exact_csv.py read
python3 exact_csv.py          # writes data/exact.csv
```

Python 3 with numpy and scipy. Everything runs on CPU.
