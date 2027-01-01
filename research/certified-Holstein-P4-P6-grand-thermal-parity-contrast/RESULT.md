# Exact grand-canonical thermal charge-parity contrast: spinful Holstein P4 vs spinless P6

At each model's particle-hole center, over **0<kBT/t≤.020**, the full grand Gibbs state (all electron number/spin sectors and every oscillator excitation) obeys:

| Literal finite model | Chemical potential μ/t | Certified measurement probability |
|---|---:|---|
| Spinful P4 t=1, ω=4, g=2, U=0 | −2 | Odd electron count <3×10⁻¹² |
| Spinless P6 t=ω=1, g=1.5 | −2.25 | Even electron count <5×10⁻⁵; exactly N=3 >99.9931% |

By full particle-hole Gibbs symmetry the mean N is exactly 4 and 3, respectively, for every β>0. The stronger temperature-window bounds concern measurement distributions, not just means. Different system size, spin, oscillator frequency, coupling and μ; no isolated causal spin effect, universal pairing, dynamics, experimental or bulk phase claim.

Proof uses independently certified canonical charge hulls and full source-specific central grand gaps: P4 central U−2.291988663597t, odd gaps ≥1.291988663597 (N1/7) and .633207082065 (N3/5); P6 central U−1.834423625423 and all N≠3 gap≥.334423625423. Exact number-preserving conditional displacement makes the full grand form lower by displaced free oscillator minus4t (P4 residual onsite n(2−n) nonnegative, P6 residual zero). Independent full Fock electron and Fourier one-body occupation count gives T≥−4, all odd P4 electronic count128, P6 even32 / not3 44. In the unwanted restriction, both canonical-gap and full shifted comparison eigenvalue lower bounds hold; ordered minmax permits bounding each trace term, not an operator-exponential order assertion. Full oscillator shell multiplicities, positive exponential Taylor sums and uniform geometric high-shell tails are treated explicitly. No cutoff.

Exact independent bounds are P4 odd probability <2.56000000000000000000001e−12, P6 even <.0000497777778136177777778, P6 P(N=3)>.9999315555555062755555555. [Full independent proof and source authentication](evidence/REVIEW.md), [exact rational output](evidence/INDEPENDENT.json), [fixed author proof](evidence/AUTHOR-NOTE.md). Independent explicit factorial Taylor checks matched the original exact hosted BigInt checker byte-for-byte.

Reproduce in evidence directory: `sha256sum -c FINAL.sha256`; `python3 -B independent.py`; `sha256sum -c FINAL.sha256`. Complete manifest SHA faae2f0db4d061aaf736cf1ccc6d7ad7c5971a3007bf75a7accf189498058f53. Distinct grand-number thermal response, not previous fixed-N4 Kubo; no new eigensolve/canonical energy or official score.
