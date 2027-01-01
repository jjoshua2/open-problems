# Five physics tests from the QMBL archive

2027-01-01 UTC · [initial scope](https://github.com/jjoshua2/open-problems/commit/ff8bdde558ef8abca77c7300795ab05ab77a705d) · [gas follow-up frozen before new cells](https://github.com/jjoshua2/open-problems/commit/4a2296f9eaef86332be23118943caef76b71d733) · [first proof package](https://github.com/jjoshua2/open-problems/commit/4035b2aeb1fe13dc649ba3c598ca96c173ef7866)

| Question | Finding | Status |
|---|---|---|
| How much energy does electron–phonon entanglement save? | In the half-filled spinless chain at t = ω = 1 the cost of enforcing separability at g = 1.5 exceeds the costs at 0.5 and 2 by at least 0.025709569958 and 0.014024763816 t/site. Every maximum on the nonnegative axis lies in (0.69, 1.94). | [Bound and independent checks](holstein/README.md) · [peak proof](holstein-peer/PEAK.md) |
| Can close pairs obstruct a Wigner argument? | Moving one member of a pair at separation ≤ 1/√(2π) in unit-density coordinates saves at least 1/600 total scaled energy on a periodic planar Coulomb gas with N ≥ 100. | [Independently reviewed lemma](wigner-peer/README.md) · [conditional local order only](wigner-peer/compactness.md) |
| Does the Hubbard charge process disappear with size? | The weight of the globally no-double-occupancy sector is exponentially suppressed at fixed U. The signed kinetic fraction from all hops changing the count has a lower limit of at least 32.53% at U/t = 4. | [Analytic argument plus 57 numerical cases](hubbard/README.md), analytic extension awaits independent review |
| Does the bond-to-magnetic susceptibility ratio always increase by more than tenfold? | The factors at 16, 18, 20, 26 sites are 70.78, 75.32, 42,755 and 5.12. The last cell rejects the threshold. | [Numerical diagonalization and selection rules](spin/README.md) |
| Are triples intrinsically stronger in three dimensions? | The isolated free-state contribution relative to doubles is larger in 2D throughout the tested comparison. Normalization by pair amplitude fails a separate held-out gate. | [Perturbative diagnostic](gas/README.md) · [all matched comparisons](gas/pairs.csv) |

## Interpretation

The Holstein quantity is the energy per site lost by demanding an electron–phonon separable state. It does not measure entropy. The two independent contractions check the same frozen trial using different operator decompositions and interval methods. The independent checks here are separate AI-assisted mathematical and computational reviews within one project. No human referee, formal proof checker or leaderboard verification is implied. The optional [strong-coupling series](holstein-peer/ASYMPTOTICS.md) remains a proposal.

For the 2D electron gas, if the [announced planar calibration](https://arxiv.org/abs/2612.00414) holds in the precise form listed in the supplement, the probability that a uniformly tagged Voronoi cell fails fixed positive support and angle tolerances around a regular hexagon tends to zero. For compatible tori, first take the thermodynamic limit, then dilute with scaled excess per electron η tending to zero. The conditional bound is proportional to 9/√rₛ + η, with an unknown tolerance-dependent multiplier and rₛ ≥ 625. No transition density or common global orientation follows. The [previous unconditional geometric bounds](../certified-heg2d-voronoi-six-facet-shape) retain their own tolerances. The announcement defers proof details. The open dependency is the external localization and calibration, especially the signed-pair inequalities and their interval certificates. Replaying our disk constants cannot close that gap.

## Reproduce and audit

The subdirectories give inputs, methods, commands and raw logs. Use a clean scratch copy for regeneration. Python 3.12, NumPy 2.3.5, SciPy 1.17.0 and GNU C++ 14.2 were used on Xeon Platinum 8573C CPUs. Set OMP_NUM_THREADS and OPENBLAS_NUM_THREADS to 1. The numerical eigensolvers use binary64. Seeds are fixed in source. Times in the numerical logs are CPU seconds where shown. There were no GPUs, Markov chains, entry submissions or official verifier runs.

    sha256sum -c SHA256SUMS
    (cd holstein && python exact.py trial4.json && python exact.py trial6.json && python power.py && python forward.py)
    python holstein-peer/independent.py
    python holstein-peer/check.py
    python wigner-peer/check.py
    (cd gas && python check.py)
    python summarize.py
    (cd hubbard && python bounds.py)

The raw 26-site cache is reproducible from orbit.cpp. With that cache present the summary also checks dimension closure. Rerun the commands in the individual directories to rebuild numerical logs. Runtime fields can vary. The claims and dated logs at the repository root track the decisions and retry conditions.
