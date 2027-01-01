# Exact finite-temperature staggered charge versus spin response, spinful Holstein P4

For literal t=1, ω=4, g=2, U=0, four-site periodic Holstein in the full fixed-2+2 ensemble, at zero external field and **0<kBT/t≤0.020**, the static isothermal susceptibility of the staggered electronic charge A=Σ(-1)^j(n↑+n↓) and normalized-in-the-same-way spin difference Z=Σ(-1)^j(n↑−n↓) obey

* χA≥66.620468172705/t;
* 0<χZ≤6.931708294521/t;
* **χA/χZ≥9.610973996895**.

For physical staggered Sz=Z/2, the ratio is at least 38.44389598758, but this is not equal normalization. Translation gives zero means, and the derivation retains the full infinite oscillator Gibbs trace. Uniform displaced oscillator cancels exactly for electronic observables; the complete relative trace tail and spin selection control the thermal correction. No actual monotonicity, phase transition, thermodynamic limit, new energy, or claim about an all-M ensemble.

Independent exact review PASS, source provenance and complete derivation in [DERIVATION.md](evidence/DERIVATION.md), [independent review](evidence/INDEPENDENT.md), [fixed exact output](evidence/EXACT.json). Reproduce in evidence directory: `sha256sum -c FINAL.sha256` and `python3 -B exact.py | cmp EXACT.json -`. Earlier zero-T and full thermal occupancy evidence are explicitly linked in derivation; no new target run.
