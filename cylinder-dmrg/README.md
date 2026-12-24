# Spin-symmetric DMRG on cylinders (index items X-cylinder-dmrg, X-heisenberg-cylinder-dmrg and X-hubbard-strips-dmrg)

SU(2) DMRG in block2 for the leaderboard verifier's own J1-J2, Heisenberg and t-J lattices, with the final state cut to the largest size that the verifier contracts by default (2,000 Tflop).

| File | What it does |
|---|---|
| `cyl.py run INSTANCE OUT ORDER 400:4n,1000:4` | grows a state; saves after every sweep and resumes. `PIN=3:1,4:1` puts a potential on columns 3 and 4 in the first sweeps |
| `spec.py INSTANCE OUT SPEC.npz` | the spectrum at every bond, by spin |
| `alloc.py INSTANCE SPEC.npz 1930` | how many multiplets to keep at each bond for that many Tflop. It keeps a multiplet when its weight is above a threshold that grows with the square of the bond size |
| `BONDS=SPEC.alloc.json cyl.py export INSTANCE OUT PACKED` | two-site and one-site sweeps at those bond sizes, then the multiplet blocks |
| `build.py PACKED OUT.h5 [SHA256]` | the verifier's MPS file, bit for bit the scored one with h5py 3.16.0. Needs only numpy and h5py |
| `finish.py` | publishes the entries in `entries.json` |
| `strips.py`, `strips_export.py` | the same for the Hubbard model (4x16 cylinders, no win) |

`QMBL_VERIFIER` and `QMBL_DATA` name the verifier's folder and the data folder of the qmbl repository.

Choosing the bond sizes matters: 1,000 multiplets everywhere cost 3,060 Tflop on the 8x16 cylinder. Sizes between 772 and 952 at the bonds in the bulk cost 1,940 and lose 0.0044 of the total energy of -253.7232.
