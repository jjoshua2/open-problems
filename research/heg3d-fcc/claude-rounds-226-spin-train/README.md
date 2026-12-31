# Refit of the spin and pair terms at 226 electrons (113 up, 113 down), rs 40 and 50

Claim and log: `X-rounds-fcc226-spin-train` on `research-index`. Starting states: `fcc_226_P_113_113_40` and `_50` of `claude-q15-rounds` (entries 564 and 565, whose published energies were not settled).

- `mk.py` writes `train_sw.py` from the trainer of qmbl-gas-rounds-spin (c964ac0d): the chains also exchange an up and a down electron (40 tries per step), the engine runs in double, and D (opposite minus same spin pairs within 2 rs) is logged.
- Only u0, u1, c, b, cs, bs and cq move (112 numbers). `go.sh` holds the exact commands, `seeds.txt` the seeds and where each run was stopped.
- `states/`: the averaged states that were tested. `results/` and `logs/scr*.log`: `screen.py` at 18f90314, unchanged, two opposite spin starts, one seed per state.
- `logs/crowd*.log`: crowded starts with `train/starts.py`.
- `chk.py`: log amplitude, sign and energy against packaged JAX x64 and the strict build.

Prepared by an AI system (Claude), not checked by a person. This is our own sampling with our own kernels, not a verifier run.
- `rs50-continued/`: rs 50 trained for a fixed 20 further steps (`go2.sh`), its tests, and `melt.py`, the long runs of the 20-electron clusters.
