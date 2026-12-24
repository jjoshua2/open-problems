# Independent upper screens (not certified)

All data/code in sibling `lts_hubbard_multiref/`, CPU only. The purpose was to avoid spending on unpromising large-scale methods:
- `screen.py`: 128 random nonorthogonal auxiliary-field Slaters, global/sparse/plaquette/importance-centered fields. Best floating energy −0.597866599; worse than existing rigorous −0.643652.
- `projected.py`: independent 32 HF starts, SU(2) S=0 Gauss–Legendre projected kernels and translation-projected 12-reference Ritz basis. Best approximately −0.60609 (single spin+translation nearly same), worse than existing upper. No interval certification attempted.
- `spin_ci.py` and `grow_ci.py`: localized SCDM occupied and virtual orbitals, product of selected spin determinant subspaces; 321×321 singles reached −0.6433840449; residual-ranked same-spin double growth 449²→641²→897² reached −0.6453468379, −0.6467994681, −0.6482200854. Strongest numerical candidate improves own upper by 0.00457 but expensive compact cert and much weaker than competing MPS. Schmidt truncation 128→256 gives −0.6458914468→−0.6479000939; rank64 insufficient (−0.6422491). Preserved numeric matrices only; no rigorous or registry claim.
- `cluster_ci.py`: extensive product of localized orbital cluster states, each solved self-consistently. 2×2 groups give −0.61752; 2×4/4×2 groups best −0.63588320. Extensive but missing interblock entanglement. No certification attempted.

All runs finished. Future directions if desired: robust exact interval evaluation of already available strong MPS, or more scalable reduced-density-matrix dual with higher-order constraints (strong pending competitor suggests this has greater payoff than further Slater CI). The final rigorous lower does not depend on these float screens.
