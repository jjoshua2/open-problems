# Fresh chains for the rounds states of 274 electrons, fcc, rs 30 to 80

Claim and log: `X-rounds-fcc-strict-recheck` on `research-index`. States: `../claude-q15-rounds/states`. Engine: `qmbl-gas-rounds-spin/train` at `c964ac0d`, checked against packaged JAX x64 on this machine (`probe.py`, GCC 13.3).

- `fresh.py`: chains from stored plain-state positions and from random positions, ordinary moves only.
- `swap.py`: the same with 20 tries per block to exchange a random up and a random down electron, accepted on |psi|^2. The proposal is symmetric, so the target density is unchanged.
- `spin.py`, `Dv.py`: local spin order D, the number of opposite minus same spin pairs within 2 rs.
- `results/`: logs, energies (`e`, passes by walkers, microhartree per electron) and D per block (`d`).

Paths are those of the machine that ran them. All of this is our own sampling. It is not a verifier run.

## The two-start test, `screen.py` (use this for the other cells)

1. Engine: `git archive c964ac0d62cc8e77b5f4a3876a5a2a696ea68882 qmbl-gas-rounds-spin`, or the strict one, `227b728c` (about 1.5 to 2 times slower). **Check the build on your machine first:** `mkdir runs; ROUNDS=.../qmbl-gas-rounds-spin RQ=.../claude-q15-rounds python probe.py old CELL` and the same with `new` (that one also runs JAX), then `python cmpall.py`. The old build is wrong on GCC 14.2. If the range of old minus JAX is above 1e-6, use `227b728c`.
2. States: `research/heg3d-fcc/claude-q15-rounds` on `claude-q15-fcc-20261223` (`RQ` points at that folder). `LASTPOS` points at the folder with `o*.json.ck.npz`, the last positions of the published runs.
3. Run: `mkdir runs; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4 ROUNDS=... RQ=... LASTPOS=... python screen.py fcc_188_P_141_47_40`. It draws and keeps its own seed in `runs/scr_CELL.seed`, saves after every block and goes on by itself when started again. Result: `runs/scr_CELL.json`.

Settings, not to be changed between cells: 64 walkers, 32 from alternating spins (high D), 32 from separated spins (low D). A block is 10 drift moves (step tuned to 0.6 acceptance in the warm-up), 5 plain moves at 1/8 of that step and 40 swap tries. Warm-up of 40 to 240 blocks, then 32 blocks with one energy each, or 16 if the settled D is within 3 errors of D at the end of the published run.

**Settled** means: the means of D over the last 20 blocks agree between the two groups within 2 combined errors. The rule never looks at the energy. If 240 blocks pass without that, the cell is **unresolved**, whatever its energy.

**Verdict.** Sound: settled, the two groups agree in energy within 3 combined errors, and the published energy agrees with the fresh mean within 3 combined errors. Fails: settled, and the published energy is more than 3 combined errors off. Give the shift in both cases. Never rerun a cell with a new seed because of its verdict.

Control: 274 electrons rs 40, -17602.50 ± 1.09, and rs 50, -14444.50 ± 0.63 (from `swap.py`, 128 walkers, 4,096 samples, 20 swap tries a block, starts from stored and from random positions). `screen.py` on `fcc_274_P_137_137_50` should agree with the second. It has not been run on 274 electrons here.

## Entries that do not hold, and what stands on their cells

Microhartree per electron. "Settled" is our own sampling of the same state with settled spins, not a verifier run.

| entry | cell | published | settled | too low by | listed value | our other entry on the cell | what we propose |
|---|---|---:|---:|---:|---:|---|---|
| #564 | 226 (113:113), rs 40 | -17630.86 ± 0.53 | **-17592.63 ± 1.45** | 38.2 | -17554.8 | **#496**, plain state, -17608.51 ± 0.19, lower by 15.9 | close #564 |
| #576 | 274 (137:137), rs 40 | -17630.07 ± 0.46 | **-17602.50 ± 1.09** | 27.6 | -17482.4 | new plain entry prepared, -17605.58 ± 0.17, two accelerated runs, lower by 3.1 | open the plain entry, then close #576; the corrected entry of #576 is not needed then |
| #577 | 274 (137:137), rs 50 | -14457.01 ± 0.33 | **-14444.50 ± 0.63** | 12.5 | -14334.8 | none is open | corrected entry, then close #577 |
| #565 | 226 (113:113), rs 50 | -14461.02 ± 0.32 | **-14455.44 ± 0.71** | 5.6 | -14340.3 | #494, plain state, -14438.01 ± 0.14, higher by 17.4, stays open | corrected entry, then close #565 |
| #550 | 178 (89:89), rs 80 | -9437.54 ± 0.15 | **-9435.01 ± 0.36** | 2.5 | -9382.2 | #362, plain state, -9419.48 ± 0.10, higher by 15.5, stays open | corrected entry, then close #550 |

The plain state at 274 electrons, rs 40: branch `submit-heg3d-fcc-274-137-137-rs40-capped-sjb-20261230`, page text in `new-entry-274-rs40.json`.
