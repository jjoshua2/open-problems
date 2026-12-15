# Holstein polarons on QMBL chains: exact diagonalization in a converged phonon basis

QMBL's Holstein Hamiltonian, t = 1:
H = -t Σ_<ij>,s (c+_is c_js + h.c.) + w Σ_i b+_i b_i + g Σ_i n_i (b+_i + b_i)  (no zero-point energy).

Every basis below is a subspace of the instance's Hilbert space, so each energy is a strict variational upper
bound (RULES.md: a truncated boson space is `variational`), and it decreases monotonically to the exact energy
as the basis grows. "last step" is how much the energy changed in the last enlargement of the basis.

| instance | E total (lowest found) | last step | basis | how | best value on QMBL |
|---|---|---|---|---|---|
| `Holstein/chain_4_P_e4_w4_g2` | -10.29198866359716 | 9.6e-14 | 1,294,560 | holstein_e.py, total phonons <= 28 | -10.292 (DMRG) |
| `Holstein/chain_4_P_f1_w0.5_g0.707107` | -2.3921588151412956 | 1.3e-15 | 15,576 | holstein1.py, 25 generations | -2.3808 (HF) |
| `Holstein/chain_4_P_f1_w0.5_g1` | -2.8343490235198248 | 3.6e-11 | 15,576 | holstein1.py, 25 generations | -2.8343 (ED) |
| `Holstein/chain_4_P_f1_w0.5_g1.09545` | -3.043101753316443 | 8.7e-13 | 32,366 | holstein1.py, 30 generations | -2.9435 (HF) |
| `Holstein/chain_6_P_f1_w1_g1` | -2.4714776642382605 | 1.7e-14 | 67,042 | holstein1.py, 20 generations | -2.47142 (variational state) |
| `Holstein/chain_6_P_f1_w1_g1.41421` | -3.000756231014699 | 4.4e-16 | 261,833 | holstein1.py, 25 generations | -3.0002699999999995 (variational state) |
| `Holstein/chain_16_P_f1_w1_g1` | -2.469684775113395 | 1.3e-13 | 173,691 | holstein1.py, 16 generations | -2.46968477 (ED) |
| `Holstein/chain_16_P_f1_w1_g1.41421` | -2.9988282058713973 | 1.3e-13 | 1,375,174 | holstein1.py, 19 generations | -2.99882816 (ED) |
| `Holstein/chain_30_P_f1_w0.5_g0.574456` | -2.229469402516779 | 4.6e-13 | 2,974,902 | holstein1.py, 20 generations | -2.22940011 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g0.812404` | -2.4833340347779953 | 1.2e-12 | 2,974,902 | holstein1.py, 20 generations | -2.48314011 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g0.994987` | -2.7772702630840174 | 1.9e-10 | 2,974,902 | holstein1.py, 20 generations | -2.77663454 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.14891` | -3.151794355565601 | 1.8e-7 | 2,974,902 | holstein1.py, 20 generations | -3.15082751 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.28452` | -3.6542586052738435 | 7.7e-6 | 955,219 | holstein1.py, 25 generations, phonons within 5 sites | -3.65348221 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.40712` | -4.2381723584221005 | 1.2e-9 | 1,531,644 | holstein1.py, 35 generations, phonons within 4 sites | -4.23771434 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.51987` | -4.852623198645849 | 5.0e-8 | 1,531,644 | holstein1.py, 35 generations, phonons within 4 sites | -4.8523598 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.62481` | -5.480892525454985 | 9.5e-7 | 1,531,644 | holstein1.py, 35 generations, phonons within 4 sites | -5.4804507 (VMC) |
| `Holstein/chain_30_P_f1_w0.5_g1.72337` | -6.117065059999372 | 1.0e-5 | 1,531,644 | holstein1.py, 35 generations, phonons within 4 sites | -6.1169863475 (VMC) |
| `Holstein/chain_32_P_f1_w1_g1` | -2.4696847239328266 | 3.7e-13 | 178,617 | holstein1.py, 16 generations | -2.46962 (variational state) |
| `Holstein/chain_32_P_f1_w1_g1.41421` | -2.9988281868615685 | 1.3e-13 | 1,475,616 | holstein1.py, 19 generations | -2.99833 (variational state) |

## Methods

* `holstein1.py` (one electron, periodic ring): translation-symmetric states |k; m> with m_r the phonon number r
  sites from the electron, generated from |k; 0> by repeated application of the off-diagonal part of H (Bonča,
  Trugman & Batistić, PRB 60, 1633 (1999)); optional limits on the phonon range `--R` and total phonon number `--M`.
  `converge_holstein1.py` grows the number of generations until the energy stops changing (or the basis passes
  about 3 million states); `scan_R.py` repeats that with the phonon cloud limited to R = 3, 4, 5 sites (used for the
  strong-coupling w = 0.5 chains, where the unrestricted basis grows too fast).
* `holstein_e.py` (several electrons with spin): all electron configurations times all phonon configurations
  with total phonon number <= M; no symmetry imposed.
* Sparse Lanczos (scipy eigsh, tol 0); residuals ||H v - E v|| are below 1e-13 in every run (see the logs).

## Why k = 0

For one electron, the real-space Hamiltonian has hopping -t < 0 and, after b -> -b, coupling -g sqrt(n) <= 0, so it
is stoquastic and connected; by the Perron-Frobenius theorem the ground state is unique and has positive amplitudes,
so it is translation invariant (k = 0). Numerically, k != 0 is higher for every case checked
(`logs/holstein1_other_k.log`: N = 4, 6, 16).

## Checks

* g = 0 gives -2t; the two independent codes agree: `holstein_e.py` (real space, one electron on 4 sites, M = 30)
  gives -2.8343490235198296 and its next level -2.6308294916, equal to `holstein1.py` at k = 0 (-2.8343490235198248)
  and k = 1 (-2.630829491616).
* `Holstein/chain_4_P_f1_w0.5_g1`: Marsiglio's ED -2.8343 (printed in Ohgoe & Imada, PRB 89, 195139).
* `Holstein/chain_16_P_f1_w1_g1`: Fehske's ED -2.46968477 (printed in Bonča et al. 1999), to all printed digits.
* `Holstein/chain_32_P_f1_w1_g1`: -2.4696847239328 equals Bonča et al.'s infinite-lattice value -2.46968472393287.
* `Holstein/chain_4_P_e4_w4_g2`: -10.29198866359716, equal to the printed DMRG -10.292 and CP-AFQMC -10.293(2)
  (Lee, Zhang & Reichman, PRB 103, 115123); converged to 1e-13 in M (M = 12 ... 32).

## Commands

    pip install numpy scipy
    python converge_holstein1.py h_small.json      # chains of 4 and 6 sites
    python converge_holstein1.py h_big.json        # 16-, 30- and 32-site chains (unrestricted basis)
    python scan_R.py h_strong.json 3; python scan_R.py h_strong.json 4; python scan_R.py h_strong.json 5
    for M in 12 16 20 24 28 32; do python holstein_e.py --N 4 --bc P --nup 2 --ndn 2 --w 4 --g 2 --M $M; done
    python summarize_holstein.py                   # table above (needs QMBL's targets file for the last column)

A single point: `python holstein1.py --N 30 --w 0.5 --g 0.574456264654 --gen 20`.
