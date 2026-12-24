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
