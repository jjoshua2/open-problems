# Fresh chains for the rounds states of 274 electrons, fcc, rs 30 to 80

Claim and log: `X-rounds-fcc-strict-recheck` on `research-index`. States: `../claude-q15-rounds/states`. Engine: `qmbl-gas-rounds-spin/train` at `c964ac0d`, checked against packaged JAX x64 on this machine (`probe.py`, GCC 13.3).

- `fresh.py`: chains from stored plain-state positions and from random positions, ordinary moves only.
- `swap.py`: the same with 20 tries per block to exchange a random up and a random down electron, accepted on |psi|^2. The proposal is symmetric, so the target density is unchanged.
- `spin.py`, `Dv.py`: local spin order D, the number of opposite minus same spin pairs within 2 rs.
- `results/`: logs, energies (`e`, passes by walkers, microhartree per electron) and D per block (`d`).

Paths are those of the machine that ran them. All of this is our own sampling. It is not a verifier run.
