# X-sc19-pol-low-density: HEG3D/sc_19_P_19_0 (rs 20, 50, 100)

Borrowed read-only from Claude's `research/gas-pair-amplitude` and `qmbl-heg3d-pair-amplitude` on
`fork/claude/project-thread-lvyxf2`, commit bb432ce7 (`engine/`, `theory/`, the JAX state). `engine/crowd0315.cpp` is the
0.3 / 0.15 L crowded-start check from the companion line X-sc19-polarized-pair-motion. The compiled engine binaries are
byte-compatible copies of that line's build (`g++ -O3 -march=native -ffast-math -fopenmp -std=c++17`) and are not committed.

Engine ranges for 19 polarized electrons: `47 47 10 10 6 0`.

Listed (Ha/e): rs 20 -0.03201095(5), rs 50 -0.014564975(25), rs 100 -0.007717605(10).

## Theory generator at low density
`theory/derive.py sc 19 0 <rs>` gives a finite full theory state at rs 20 (and up to rs 21), but writes NaN in every
coefficient at rs 22 and above. The pair part alone is finite (`derive.py sc 19 0 <rs> 47 47 10 0`); the NaN comes from the
three-electron stage: in `three.simple` the star value S[0] turns negative (-0.0001 at rs 22, -0.106 at rs 50), and the
rs-transfer factor built from it is not finite. See logs/derive_rs*.log.

`trim_paironly.py` turns a pair-only file into the layout of the full theory files (S, T only for the 10 S/T stars, zero
3v/3a terms), so pack.py writes the same shapes. `states/theory/sc19_polarized_rs{50,100}_pair_3b20.txt` are the pair-only
states with the rs 20 theory three-electron terms added.

## Parity
check.py (engine input in rs units, JAX input x rs): median ln|psi| deviation rs 20 1.6e-14, rs 50 2.4e-14, rs 100 3.3e-14.
package_configs.py's own comparison divides the packaged positions (bohr) by rs before the engine; it agrees at rs 20
(median 2e-12) but not at rs 50, 100. Feeding the same bohr positions to the engine undivided agrees with JAX to 2e-14 at
all three rs (logs/parity_*.log), so the packaged configs.npz (reference from JAX) are right and only that printed
comparison uses the wrong units at large rs.

## Continuation (15:27-15:42 EST)
- Three more damped steps at rs 20 (`rs20_d05_more.txt`): training samples -0.0319973(22), -0.0320053(17), -0.0320033(16).
  Independent 200,000 samples, seed 21: -0.0320045(5) Ha/e, 6.5 uHa/e above listed -0.03201095(5) (spread 1.21).
- rs 50, damped training from the scaled rs 20 theory state: -0.0144881(19), -0.0145377(12), -0.0145548(8).
  Independent 100,000 samples, seed 21: -0.0145567(4) Ha/e, 8.3 uHa/e above listed -0.014564975(25) (spread 1.60).
- rs 100, damped training from the scaled rs 20 theory state: -0.0076667(11), -0.0076976(6), -0.0077078(4).
  Independent 100,000 samples, seed 21: -0.0077107(2) Ha/e, 6.9 uHa/e above listed -0.007717605(10) (spread 0.13).
- rs 20 further-trained state scaled by (50/20)^0.7 (`states/theory/rs50_from_trained_rs20_more.txt`), 20,000 samples:
  -0.0145417(13), worse than the rs 50 trained state.
- Three more damped steps (seed 17) from the trained rs 50 and rs 100 states are running.

## Continuation 2 (15:42-15:53 EST): training plateau and clumped trained states at rs 50, 100
- Three more damped steps (seed 17) at rs 50: training samples -0.0145578(9), -0.0145576(5), -0.0145589(6) (listed -0.014564975).
  At rs 100: -0.0077101(4), -0.0077107(5), -0.0077114(4) (listed -0.007717605). Training has plateaued about 6-7 uHa/e above listed.
- Crowded starts (1.0, 0.3, 0.15 L, 8 chains, 3000 moves) FAIL for every trained state at rs 50 and rs 100:
  chains started at 0.3 or 0.15 L stay clumped (mean distance 0.57-0.95 L) at a much higher ln psi^2 than the ordinary state.
  rs 50 trained: clump ln psi^2 about 725 vs 93 ordinary. rs 50 further-trained: 330 vs 94.
  rs 100 trained: 2650 vs 131. rs 100 further-trained: 2258 vs 131.
  So the trained rs 50 and rs 100 energies are not valid variational bounds; training found a clump mode.
  The clean states at rs 50 and rs 100 are the scaled rs 20 theory states (crowded starts clean):
  rs 50 -0.0144892(33) (75.8 uHa/e above listed), rs 100 -0.0076662(16) (51.4 above).
- rs 20 further-trained state: crowded starts clean (0.3 L and 0.15 L return to ln psi^2 about 62-66, ordinary level).
  Its independent energy -0.0320045(5) is 6.5 uHa/e above listed.
