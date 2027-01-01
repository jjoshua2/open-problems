# Exact finite grand-canonical Gibbs checkerboard and staggered susceptibility

At zero staggered field, for the literal periodic 4×4 spinless t–V source (V/t=10), chemical potential μ=20t and **0.0001≤kBT/t≤0.8**, rigorous bounds hold uniformly on the full 65,536-dimensional Fock space:

* Population of the two lowest N=8 states >99.78557%.
* Trace distance (half trace norm) from their equal incoherent mixture <0.00244142.
* Probability of precisely either alternating checkerboard occupation >91.0309%; the two outcomes have exactly equal probability by translation.
* The normalized staggered order M=(Σ(-1)^(x+y)n)/8 has mean zero and static susceptibility **0.7149/(kBT)<χ≤1/(kBT)**, with χ differentiating H−hM with respect to the energy h.

This is the finite-temperature regime above the tiny exact tunnel splitting and far below other levels, not spontaneous symmetry breaking or a thermodynamic transition. It uses existing independently certified spectra, full charge diagram and transition lower bound; no target solve, new variational energy, or official score. See the [independent full derivation](evidence/REVIEW.md) and [exact rational output](evidence/EXACT.json). In the evidence directory, run `sha256sum -c FINAL.sha256` and `python3 -B exact.py | cmp EXACT.json -`. Manifest SHA256 3b0ee272723528669fb2f5571134eac52f6f6539cdd81f56fa334c42f2f73fae, immutable original data and proof pointers in the packet.
