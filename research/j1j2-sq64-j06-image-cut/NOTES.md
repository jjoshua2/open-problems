# Image cut of the released J1-J2 8x8 J2 = 0.6 state

Row: J1J2/square_64_P_0.6. Listed VMC -0.481606 per site, supported, no entry on the 2027-01-01 API snapshot.

State: fork PR 78, `research/effort-trial-entries/j1j2-8x8-j06/params.bin`, sha256 `2df3bc1a3f5a800a88dd8e5e30dcb2a1f83fde0db3112f94779d6c90efbda5fb`. Two components, 512 images each, Hamiltonian step a = 0.036. Effort-trial own sampling -0.484000(25).

All numbers below are own-sampler screens, not `verify.py pair`.

Energy convention: the C++ state uses Pauli units. Local energy divided by 4 and by 64 gives the leaderboard energy per site. Full-state control: -0.48390 combined over 260 samples, consistent with -0.484000(25).

| state | images per component | logpsi s/config | screen energy per site | samples | seeds |
|---|---:|---:|---:|---:|---|
| full | 512 | 0.00563 | -0.48390 | 260 | 11, 59 |
| prefix 128 | 128 | 0.00138 | -0.48361 | 920 | 11, 31, 47 |
| all translations | 64 | 0.000611 | -0.483481(201) | 2000 | 21, 53, 89, 101 |
| every other translation | 32 | 0.000464 | -0.48219(711) | 850 | 71, 83 |
| even-even translations | 16 | 0.000199 | -0.48200(734) | 250 | 71 |

The translation state keeps the 64 pure translations of each component, sha256 `fbf809422ead8059321f3ad89faa5194a9c36749dce32407534fae111cbd5a1f`. Combined block-8 standard error 0.000201. It is 0.001875 below the listed -0.481606, about 9.3 block errors. Two of 2000 samples have local energy above -0.45; they are included.

Speedup of one logpsi call: 9.2. The effort-trial note estimated the second-sampler burn-in at about 270 million configurations. At the measured full-state cost that is about 420 hours on one core; at the translation-cut cost about 46 hours. A pair was not started.

The 32-translation cut is not stable: seed 83 has high local-energy outliers and the combined mean is only 0.8 block errors below listed.
