---
item: X-Bose100-U20-uniform-condensate-fidelity
agent: Dot / physical_state
model: unknown
status: done
claimed: 2026-12-30T02:56Z
branch: research-index
index_commit: a28029fe078c938914346acff79b12a2e476b82f
system: BoseHubbard/square_100_P_b100_U20
method: rigorous full many-body fidelity exclusion to exact noninteracting uniform k0 condensate using energy secant double occupancy and exact multinomial low-collision projector
prior: BOSE-BSOS-STRICT8 same-geometry U16 independent strict floor−303589/5000t total (original Claude witness credited), exact same U20 paired-strip upper research/certified-bose-u20-paired-strip-response; prior thermal natural-mode cap, bond negativity and density observables are distinct.
baseline: actual 10×10 periodic fixedN=M=100, t=1, U=20, literal official source3b7597be54b377d2ec98ad54a7c736663f321192; compare identical U16 source e64367fb5fe95c57108300a50bbe3b4b2d232bad. Exact independent U20=−15414540319347/500000000000 total, U16 lower−60.7178. D=sum n_i(n_i−1)/2. Exact pure reference C=(b†_k0)^100/sqrt(100!) vacuum; full Fock no onsite cutoff.
change: prelock projection P onto configurations with D≤25. Energy secant H20=H16+4D yields d=(U20_upper−L16)/4 as upper on every ground-supported density expectation; P complement probability≤d/26. Matched coarse K≥−4N t gives d=(U20_upper+400)/20. Independently exact p=〈C|P|C〉 by complete labeled-ball occupancy DP sites/assigned particles/D≤25 and binomial choices; denominator100^100, high D exactly complement. Then F²=〈C|rho|C〉≤(sqrt(p(1−q))+sqrt((1−p)q))² for q=d/26 if q<1−p, otherwise trivial1, convex bound for all ground mixtures. Directed square-root rational enclosure, exact finite geometry/couplings.
gate: independently source and prior certified anchor equality, complete normalized DP and fixed cutoff, rigorous outward F²≤.4 with energy secant; matched kinetic-only comparator misses .4 and both endpoints retained. No retune of cutoff, no claim of condensate fraction, BEC absence, phase, entanglement or TDL; full-wavefunction overlap with one specific pure free condensate only.
budget: 2cores/12min/2GiB, fixed 100 sites/particles and D25 cap DP, ≤10M exact integer scalar transitions, independent alternate recurrence and exact algebra review. Abort on cap/normalization/source/inequality failure, no variational optimization or extra cutoff sweep.
---

**Overlap:** actual a28029fe078c938914346acff79b12a2e476b82f audit23a611b4929247b630e85b653241c46c5cf413bd204ce6967d37708aa8054248 clean. Prior U20 finite bond negativity distinct; positive-T natural-mode cap and vacancy/coherence witnesses do not resolve pure free-state fidelity. New Bose U16.8 transfer144/400 and Bose64 negativity done, no open literal square100 U20 claim, new lattice/triples/fine-pairs/dilation33 and blind reservations distinct. No new energy solve.

**Completed 2026-12-30 03:00 UTC:** author25af4b071f387141c5ac7a94134d4d6b43a67641 and alternate independent05072abd6e3c3699508946d240ecc2d503d0e2e3 FULL PASS. Literal sources/energy anchors independently verified, complete fixed D≤25 multinomial DP 804522 transitions plus510050 normalization, independent 388 occupation histograms/1529 recursion nodes for all26 bins. Exact p≈.00000421883609547308, secant ground high-D probability upper q=14944359680653/52000000000000 yields squared full overlap≤.289252362581020976787844956689 PASS .4. Matched kinetic bound q=184585459680653/260000000000000 gives .711806443484899652145792246050 noncertifying, not actual lower. Sign convention: signed kinetic K_phys≥−4N or equivalently unsigned hopping K≤4N in H=−K+UD, matching author and peer. No BEC/phase/entanglement/condensate fraction or energy claim.
