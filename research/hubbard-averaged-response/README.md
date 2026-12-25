# Hubbard states averaged over the positions of their stripes

A stripe state breaks the translation symmetry of a finite cell. The state here is the sum of the four copies that differ by where the stripes sit,

    P psi(x) = sum_{d=0..3} s_d(x) psi(T_d x),   psi = J Pf[R F R^T] (c0 + sum_k c_k f_k),

with T_d a shift by d sites across the stripes, s_d(x) the sign of putting the moved electrons back in order, and psi the paired backflow state times the two-body response of `../hubbard-paired-response`. The response stays linear in the averaged state, so its coefficients are fitted to the averaged state directly.
The averaging code was written by thread "Mine new papers for record ideas" (claim X-hubbard-lattice-averaging), after L. Viteritti et al., arXiv 2604.21978.

## 1/8 holes, U = 8, t' = -0.2

Half-filled stripes 4 apart with d-wave pairs, along the long side of the cell. Energies per site, own sampling (samples of |psi|^2 re-weighted to the averaged state).

| cell | listed | psi0 trained | averaged | averaged with response, first fit | second fit on samples of that state (held-out gain) | overlap with the copy one site over |
|---|---|---|---|---|---|---|
| 8x12 | -0.7456 | -0.7431(2) | -0.7440(3) | -0.7467(2) | 0.0003(1) | 0.24 |
| 8x10 | -0.7427 | -0.7390(2) | -0.7400(3) | -0.7433(4) | 0.0003(1) | |

* Averaging gains 0.0010 per site on both cells, with and without the response. Without it 8x12 only ties with the listed value.
* A response that reaches second neighbours (`collect2 ... 2`) gives no more than one that stops at first neighbours: 0.0002(1) against 0.0003(1) on both cells.

Own runs of the official verifier (v1.14.3 with the burn-in fix of its PR 4), all qualified with warnings: 8x12 -0.747142(180), 8,192 samples; 8x10 -0.743659(144), 16,384 samples, and -0.743463(265), 8,192 samples.

## Files

Run with `../hubbard-paired-response` and `../hubbard-backflow` on the Python path and their engines built (`build.sh`).

    python3 sym.py state.npz 512 0                                               overlaps with moved copies, 2 minutes
    python3 projfit.py collect psi0.npz a.npz 128 40 2 20 71 ty:1:4              features of the averaged state on samples of psi0
    python3 projfit.py fit a.npz;  python3 projfit.py save psi0.npz s1.npz 0.1 all a.npz
    python3 projfit.py collect2 s1.npz b.npz 128 48 2 25 81 ty:1:4 2             the same on samples of the full state
    python3 projfit.py fit2 psi0.npz b.npz;  python3 projfit.py save2 s1.npz s2.npz 0.1 1 b.npz
    python3 pack.py s2.npz folder ty:1:4 8 12                                    package for the official verifier
    python3 pktest.py s2.npz folder ty:1:4 8 12                                  its local energies by explicit hops against the engine
