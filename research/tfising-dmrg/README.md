# DMRG for the open-edge square Ising rows

Research code for backlog item Q-19-ising. Nothing here is an entry.

- `z2ising.py`: two-site DMRG written for this one model. The parity of the sites to the left labels every bond state, so a site tensor is a single matrix and every coupling operator has one parity block. Single precision, four worker threads, saves after every sweep and inside long ones.
- `export_z2.py`: applies the exact Hadamard rotation, writes the verifier's file and contracts it with the verifier's own code in double precision.
- `ising_dmrg.py`, `ising_dmrg2.py`, `export_score.py`: the same with TeNPy, used to check the first.

Check: 4x4 at h = 3 gives -50.1866238827 in double precision (exact: -50.1866238828), and the exported file passes every gate of the official verifier. On 11x11 at h = 2.9 and bond dimension 256 it reaches the TeNPy energy to 0.0002 in the total in a quarter of the CPU time (9 s against 37 s a sweep).

    python z2ising.py 11 2.9 64:1e-3,128:1e-4,256:1e-5,256:0,512:1e-6,512:0,512:0,768:0,768:0 runs/11_2.9
    QMBL_VERIFIER=/path/to/verifier python export_z2.py runs/11_2.9 square_121_O_2.9.json state.h5

`export_z2.py --loss 1e-10` rounds every row of a tensor according to its weight in the state (allowed infidelity per site), which brings a bond-768 file for 11x11 from 261 MB to under 100 MB and moves the energy by less than 1e-6 in the total. `entries11.py` writes the entry folders from the verifier's output, `extrap.py` estimates the 21x21 energies from 7x7 to 12x12.

## 21x21: a sampled state

DMRG is too expensive there. The state is positive, with s = +1 or -1 on the sites:

    log psi(s) = 1/2 s.J.s + sum_R [ a.u_R + c.tanh(B u_R + b_R) ] + log 2cosh( m.s + sum_R d.tanh(t_R) )

t_R are 16 linear filters of the 7x7 spins around site R and u_R = log cosh(t_R). The last term lets the state describe both magnetised sectors, which it needs for h < 3.

- `vmcc.py` optimises it with stochastic reconfiguration, using the compiled kernels of `kern.cpp` (`g++ -O3 -march=native -mprefer-vector-width=512 -ffast-math -fopenmp -shared -fPIC -o kern.so kern.cpp -lmvec -lm`, needs AVX-512).
- `transfer.py` starts a large lattice from a trained small one. `vmc.py` is the state in JAX, and `state.py` is what the official verifier loads.
- `measure.py` measures a state from random spins and compares local energies with the verifier's own operator. `refpsi.py` writes the reference for `logpsi-check`.
- `states21/` holds the 21x21 states.

    python vmcc.py 21 2.9 runs/w21_2.9 --init START.npz --steps 300 --mu 0 --gap 2 --diag 1e-6 --eval 40 --threads 4

**The damping matters most.** Going from `--diag 1e-3` to `1e-6` of the mean diagonal, solved in double precision, took the variance on 11x11 at h = 2.9 from 0.033 to 0.0013 with the same parameters. Networks with twice the filters or 9x9 windows gained nothing at the old damping.
