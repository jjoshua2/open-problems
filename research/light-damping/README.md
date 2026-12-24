# Damping of stochastic reconfiguration, tested outside Ising

`jk.py` trains a filter-Jastrow state with a learned phase on the open L x L J1-J2 model (kernels in `jk.cpp`, built as `jkern.so`: `g++ -O3 -march=native -ffast-math -fopenmp -shared -fPIC jk.cpp -o jkern.so`; geometry from `../tfising-dmrg/vmcc.py`, which has to be on the Python path). `testjk.py` compares local energies and derivatives with an independent implementation on 4x4. `arms.sh` runs several dampings from one start on the same samples. `logs/` has every run.

Energies are per site in S.S units, open 10x10, J2 = 0.6. Our DMRG energy there is -0.467855.
