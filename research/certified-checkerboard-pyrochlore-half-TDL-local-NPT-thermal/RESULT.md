# Certified checkerboard and pyrochlore local tetrahedron pair-cut negativity at finite temperature

Ordinary nearest-neighbor spin-1/2 Heisenberg antiferromagnets, physical J=1, compatible thermodynamic-limit sequences. Use the exact norm-one decomposable tetrahedron witness and six ordered 2+2 cuts from [the previous independently certified pyrochlore ground result](../certified-pyrochlore-half-TDL-tetra-pair-cut-NPT/RESULT.md). The new transfer yields the checkerboard ground bound and finite-temperature quantitative negativity for both models. Standard nonlogarithmic negativity of the aligned average local reduced density (and hence also the average of individual-cut negativities by convexity) is at least the following. Values shown as exact fractions, not estimated entanglement or new energy bounds.

| kBT/J | Checkerboard lower | Pyrochlore lower |
|---:|---:|---:|
|0|45261291/250000000 = .181045164|1136423/7500000 (prior)|
|1/10|72658873/723750000 ≈ .100392225|168391/2412500 ≈ .069799378|
|17/100|28471373/705375000 ≈ .040363456|31649/3526875 ≈ .008973666|
|1/5|9533873/697500000 ≈ .013668635|0 (nonwin)|
|1/4|0 (nonwin)|0 (nonwin)|

At T/J=.1, gains versus the clipped ordinary entropy ceiling ln2≤.7 are 611829037/48250000000 and 16804961/1447500000. The generic uniform ceiling already gives zero for checkerboard at .2 and pyrochlore at .17; the new certified positive bounds survive. Zero here means this witness does not certify negativity, not absent entanglement.

## Proof

Each lattice consists of K4 tetrahedra with two disjoint covers, each covering all sites once. In the checkerboard crossed plaquettes have parity-odd lower-left origins; (even,odd) and (odd,even) yield the two covers. In the pyrochlore a tetrahedron is a diamond endpoint star, and the A/B endpoint stars separately partition the spin sites. Every exchange bond appears exactly once, each site in two tetrahedra, and the mean local H_t=2e for e=physical energy/site.

Subadditivity for both covers gives s=S(ρ)/N≤mean_t S(ρ_t)/4. H_t has physical energies −3/2, −1/2, 3/2 with multiplicities 2,9,5. Compare each tetrahedron density to the local full-rank reference proportional to 2^{-(H_t+3/2)}, partition Z=57/8. Nonnegative quantum relative entropy gives S(ρ_t)≤ln Z+ln2(Tr ρ_t H_t+3/2). Since H_t+3/2 is PSD, using upper log constants in both terms is valid. Positive Taylor partial sums e² through degree5 >57/8 and e^.7 through degree3 >2 certify lnZ<2 and ln2<.7. Thus

s ≤ [2+(7/10)(2e+3/2)]/4 = 61/80 + (7/20)e.

For finite-volume Gibbs states at a fixed 0<T≤1/4, the pure ground/trial state gives f=e−Ts≤U+o(1) on compatible tori. Prior certified U_checker=−510783873/10^9 and U_pyro=−4886423/10^7. Rearrangement by positive 1−7T/20 yields

limsup e(T) ≤ (U+(61/80)T)/(1−(7/20)T).

Since U≥−3/4, the derivative (61/80+7U/20)/(1−7T/20)^2 is positive (numerator≥1/2), hence the certified lower negativity curve is nonincreasing. The positive floors at T=.2 and .17 respectively hold for all smaller nonnegative T; this is monotonicity of the bound, not the real observable. No thermal energy was newly fitted: this is a deterministic upper estimate for applying the local witness. At T=0 use prior near-ground energy upper directly. The norm-one witness mean over all six ordered cuts is I/2+(2/3)H_t−P2, with P2 PSD. Therefore standard negativity liminf≥max(0,−1/2−4 e_bound(T)/3). The same inequality holds for average cut negativity by convexity. It is not an each-tetra, individual-cut, phase, transition-temperature or long-range entanglement assertion. Compatible thermodynamic sequence scope; no finite-size ground energy inferred from illustrative L6/L3 geometries.

## Independent evidence

The independent third review additionally verifies all 256 matrix entries of the six-cut identity, six rank-three projectors and partial transpose norm, independently enumerates all graph edges via pair distances and colors the clique intersection graph, and confirms all ten rational rows. Original final review SHA256 274bf5148fef47537b70e417fc3b8bb2acfb549886ebbaa6d6e674ea5ca6acca (the archived version removes internal receipt references). Root exact A uses explicit 16×16 integer Pauli/swap polynomial and projector traces, direct crossed plaquette/diamond endpoint geometry, and Fraction arithmetic. B uses independent binomial magnetization multiplicities, graph K4 clique search and metric adjacency with independently labeled two covers, and Fraction arithmetic. Both matched all ten rows and literal sites/tetrahedra/edges/covers/cuts exactly. Checkerboard L6: 36 sites,18 K4,108 edges,9+9 covers,108 ordered cuts; pyro L3:108 sites,54 K4,324 edges,27+27 covers,324 ordered cuts. A20/B23 generic controls incl mutation rejection; actual native all exit0, empty stderr, aggregate actual wall1.161074s, child HWM13,440KiB, CPU2 or3 fixed one at a time, AS128MiB, no target reruns. Both prelocks and final manifests verified. Gates all PASS: new checker ground≥.18; checker T=.2 and pyro T=.17 positive; ≥.005 gain at .1 both; pyro ground comparator exactly reproduces existing result. All fixed temperature nonwins retained.

The source pins, exact actual rows and all geometry records, native/generic/mutation receipts, executable code, original source and receipt manifests, scope and independent read-only final review are in [proof.tar.gz](proof.tar.gz). See prior proof for the exact four-spin witness matrix identity; no new local witness fit or energy/official QMBL score.

Archive SHA256 `271646746f5699786627e073af4b53ffe90b544b9314e17f063e570b63958bb1`, 49,721 bytes; all 38 archived manifest entries restored and independently hash-checked locally. Includes `ARCHIVE.sha256`, `A/B` exact PRELOCK/FINAL and `run.py` (run in a new copy without existing outputs; original one-shot authentication binds the original run). Native observed RSS is cumulative child HWM and postchecks, not a kernel RSS hard monitor. No new energy ledger or science submission.
