# Spin-symmetric DMRG for the open J1-J2 squares

Research code for index item Q-19 (`research-index` branch). It is not a leaderboard entry.

- `run.py` optimises the ground state with two-site DMRG in block2, keeping whole spin multiplets (total spin 0), in snake order. It saves the state after every sweep and resumes from the last one.
- `export.py` expands each multiplet of spin j into its 2j+1 states with Clebsch-Gordan coefficients and writes the verifier's MPS file. The expansion is exact. The stated energy is block2's own value for the stored state.
- `pack.py` writes a state as its multiplet blocks (about 180 MB instead of 1.1 GB), and `build.py` turns them into the same verifier file, bit for bit. `build.py` needs only numpy and h5py 3.16.0.
- `cost.py` prints the memory and operations the verifier will need, before a run.

```
python run.py 8x8 0.5 400:6,1000:7 2     # lattice, J2, multiplets:sweeps, threads
python export.py 8x8 0.5 state.h5
python op_verify.py mps-score --instance-file square_64_O_0.5.json --mps state.h5 --seed 1 --variance no --out score_1.json
```

Needs `block2`, `h5py` and numpy; `cost.py` needs a checkout of the verifier.

**Check:** on the open 4x4 cell at J2 = 0.5 the exported state scores -0.469097309138 per site in the official verifier with every gate passed, including the variance. Exact diagonalisation gives -0.4690973.

**Size limits:** each multiplet becomes about 4.4 states here. At the verifier's default limit of 2,000 Tflop that allows about 1,000 multiplets on 8x8, 800 on 10x10 and 650 on 12x12.

**Saved states:** the packed blocks are on branch `q19-j1j2-states`.

The paths at the top of the scripts are those of the machine they ran on.
