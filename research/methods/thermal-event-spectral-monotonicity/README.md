# Conditional spectral-energy test for thermal event monotonicity

## Reusable theorem (finite systems)

For any finite Hermitian Hamiltonian H and fixed nonzero, nonidentity projective event P (or any fixed POVM effect 0 <= P <= I with both P and I-P nonzero), define Z_A(β)=Tr(P exp(-βH)), Z_B(β)=Tr((I-P) exp(-βH)), p=Z_A/(Z_A+Z_B). In the energy spectral decomposition, each weight Tr(P Π_j) and Tr((I-P) Π_j) is nonnegative, even **when P and H do not commute**. Conditional spectral energies E_X=-d log Z_X/dβ therefore satisfy dE_X/dT=Var_X(H)/T²>=0 (k_B=1). Differentiating gives dp/dT=p(1-p)(E_A-E_B)/T². These are conditional spectral means for a measurement outcome, not the energy of a post-measurement state.

To certify increasing p on [T1,T2], it suffices to show E_A(T1)>E_B(T2) with strict directed intervals. For decreasing p use E_A(T2)<E_B(T1). Given endpoints that straddle a chosen probability threshold, continuity and the strict derivative certify a unique crossing **on that interval**. This is a sufficient condition, not necessary; overlap of the bounds does not establish any sign. Infinite systems require a separate uniform limit or trace argument. This generalizes the independently audited commuting vortex-sector method in [Kitaev finite thermal](../../certified-kitaev-finite-thermal) to nonconserved observables and could complement [event-rank entropy bounds](../../certified-tj-thermal-proximity) when conditional spectral energies can be enclosed (the entropy bounds alone do not provide them).

## New noncommuting calibration and negative control

Two open transverse Ising spins, H=-Z1 Z2-(2/3)(X1+X2), illustrative off-list calibration, Pauli units and k_B=1. P is the aligned-z outcome projector, diag(1,0,0,1). H and P do not commute. Eigenvalues are (-5/3,-1,1,5/3), and P's spectral weights are (4/5,1,0,1/5), independently confirmed by integer polynomial spectral projectors of 3H. Thus H energy and conditional partition sums can be rigorously enclosed by positive exponential series; no simulation or approximation to the Hamiltonian is required.

The exact integer checker verifies:
- Strictly **increasing** p for T in [1/8,1/4].
- Strictly **decreasing** p for T in [3/4,2].
- p(3/2)>3/4 and p(2)<3/4, so a unique p=3/4 crossing occurs in (3/2,2) on the decreasing interval.

This supplies a negative control against assuming order probability always decreases with T even for the ferromagnetic Ising model. It does not establish the total number of crossings globally, a thermal transition or any new QMBL entry. Approximate intuition: p=.80096 at T=.125 and .83788 at T=.5; low heating initially increases alignment because the first excited level is perfectly aligned, despite the quantum ground state's smaller alignment weight. These decimals are illustrative, not used in proof.

Run `node verify.js`: exact BigInt fixed-point directed 100-term Taylor sums with geometric positive-tail enclosure, exact matrix spectral identities, exact cross-multiplied derivative/crossing tests. Verified in the independent JavaScript evaluation with an additional hand-derived spectral weight construction; separate independent Bell-block and directed rational exponential audit passed. See [independent audit](INDEPENDENT_AUDIT.md) and [checker](independent_verify.py).

## Next transfer experiment

For a nonconserved observable such as finite t-J hole adjacency, exact or rigorous moment enclosures of both Tr(P e^-βH) and Tr(P H e^-βH) on small calibrations may establish a real monotonic bracket. Do not assume that tilted ground floors or event-rank entropy bounds alone imply a derivative. For larger systems and conditional spectral bounds, use splitting, positive polynomial moment envelopes, and retain interval-overlap nonwins. For conserved flux sectors, the existing scalable trace-envelope candidate may yield cheap conditional means with a separate error bound, pending its own independent audit.
