# Formulas from the record book

The 8,619 published energies behind QMBL's 1,868 problems, used as one data set. The scripts look for rules that connect cells, test each rule on values held back from the fit, and turn the rules into a target energy for every open problem they reach.

- **`targets.csv`**: one row per open problem with a target. `best_energy` is the lowest energy that is listed or ours. `target` is the estimated exact energy, with the rule behind it. `room` is the difference. Energies are per electron, per atom or per site. Spin models use S·S.
- **`exact.csv`**: open problems whose exact energy is now known, with the method.
- **The coverage map** (what is understood, what is open, where to go next) is a document in the project: "Coverage map of the open quantum problems".

## Rules, tests and scripts

| Rule | Test on held-back values | Scripts |
|---|---|---|
| Size of a gas cell: bulk energy + smooth shift (exchange and RPA) + λ × free-electron shell term, λ = m/m\* | One cell left out in turn, 33 published series: typical miss 14% of guessing by the mean. Fails in 4 | `heg.py`, `rpa.py`, `smooth.py`, `series.py`, `lam.py`, `holdout.py` |
| Better states have a smaller λ. The gain of a trained state is linear in the shell term | 3D cubes at rs 5: each of 4 cells predicted from the other 3 within 10 µHa/e | `mass.py`, `samegain.py`, `mass2.py`, `mass5.py`, `bulkcheck.py`, `mass3.py` |
| The listed fixed-node energies of the 3D fcc fluids behave like averages over boundary conditions, not like the Gamma values they are listed as (QMBL has a note from the authors that says Gamma) | Shell factor of the listed rows: fixed node -0.1 to 0.3, variational rows of the same tables about 1 (unpolarized) and 2 to 3 (polarized). Scatter around a line in 1/N at rs 30, unpolarized: 26 uHa/e for the variational rows, 0.4 for the fixed-node rows. Own fixed-node runs at Gamma: 5 of 5 cells moved the predicted way | `lam.py`, `fluid_rows.py`, `twist_check.py`, `gamma_targets.py`, `fcc/heg3d.cpp` |
| Open-edge square magnets: five terms in 1/L | One size left out in turn: 0.8σ. Own simulation of 30x30, done after the forecast: -0.655460(11) against -0.6554657 | `open_square.py`, `sse/sse.cpp`, `sse/fitse.py` |
| Exact energy is concave in every linear coupling | Flagged the 4x4 Hubbard rows labelled U = 3.5981 (the energies are those of U = 3.5938, checked by exact diagonalization; QMBL knows and ruled to keep the labels) and the softest 6x48 cells at U = 12 | `audit.py`, `audit2.py`, `ed4.py` |
| Crossing: the line through (variational, fixed-node) energies of two guide states meets the diagonal at the exact energy | 26-site t-J cells: 10 times closer than fixed node. Fails on 48-site kagome | `cross.py`, `fnfrac.py`, `fnpairs.py` |
| Phase test: a gap between two states that survives projection means two phases | t-J pairing states: gap and errors shrink alike (0.97). Hubbard stripes: 77% to 91% of the gap survives | `fnfrac.py`, `fnpairs.py` |
| Gas error = variance / (c × plasma frequency) | c ≈ 1.4 (1.1 to 1.7) for plain states, 54 to 274 electrons, rs 10 to 80 | `var_gas.py`, `var_rule.py` |
| Hydrogen chains: e + a/N + b/N² in length | Fitted on 10, 30 and 50 atoms: 12 atoms within 1e-6 Ha/atom, 22, 70 and 102 atoms within 9e-5. One listed value fails by 37e-5 (102 atoms, 1.4 bohr) | `hlaw.py` |
| Hydrogen chains: what a larger basis adds per atom doesn't depend on length | 30 and 50 atoms: within 33e-5 Ha/atom from 1.6 bohr up. Fails below | `hlaw2.py` |
| Hydrogen chains: the fixed-node error per atom doesn't depend on length | 30 and 50 atoms, 1.2 to 2.8 bohr: within 24e-5 Ha/atom | `hlaw3.py`, `hchain_targets.py` |

`dots/two_electron_dots.py` solves the seven open two-electron quantum dots by two independent methods that agree to 1e-10.

## Limits

- "Size law" targets assume that the best state of a family is exact, so they understate the room.
- The curvature rule proves weighted sums over neighbouring cells. The split between cells is the smallest set of corrections, not a proof.
- The gas size formula is not used below 54 electrons in 3D at rs 5 and denser, or in 2D below rs 1.
- Energies from our own stochastic simulations are answers to compare with, not entries: QMBL's rules accept unpublished exact values only from deterministic methods.

## Run it

```
mkdir -p data
curl -s https://qmbl.org/api/qmbl.json -o data/qmbl.json          # every published row, about 45 MB
# data/progress.csv: the progress table of the research-index branch
# data/RESULTS.md: RESULTS.md of the research-index branch
python3 flat.py && python3 heg_table.py && python3 fsc.py && python3 fsc2.py
python3 cells_csv.py && python3 room.py && python3 gamma_targets.py
python3 size_rule.py > data/size_rule.txt && python3 audit2.py > data/audit2.txt
python3 targets.py            # writes data/targets.csv
python3 coverage.py           # near / soft / far / no target, by family
python3 fluid_rows.py         # are the fcc fluid rows Gamma values?
g++ -O3 -march=native -o sse/sse sse/sse.cpp && bash sse/run.sh    # about 45 minutes on 4 cores
python3 sse/results.py        # collects the simulations into sse/results.csv, which targets.py and exact_csv.py read
python3 exact_csv.py          # writes data/exact.csv
```

Python 3 with numpy and scipy. Everything runs on CPU.
