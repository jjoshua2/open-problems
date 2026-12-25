# Continuum Li atom: spin-resolved pair decomposition with asymmetric correlated Temple certificate

Official all-electron neutral Li, 3 electrons, fixed spin 2 up+1 down, no orbital basis restriction; source Atom/Li_q0_s1_none.json pinned QMBL commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and blob 4278cc8deebf82cfbdc8415c3415318c885e08eb. Original Apache license bundled. Latest exact prior −8.301249 Ha (attributed Hofacker theorem 2.1; original immutable registry source in baseline.json). Listed approximate energy −7.47798.

**New independently exact continuum total lower −8.012397691844 Ha**, gain +0.288851308156, closing about 35% of previous gap to listed variational energy. This is not an exact ground state, literature-wide best claim, variational upper result, or named-basis restriction.

## Spin pair decomposition and optional occupancy dual

Number the up-electrons 1,2 and down-electron 3. Let h_i=−Δ_i/2−3/r_i. For a=63/100 exact, split
H = A_s(1,2)+A_o(1,3)+A_o(2,3),
A_s=a(h_i+h_j)+1/r_ij,
A_o=(1−a)h_up+(1/2)h_dn+1/r_ij.
Every kinetic and nuclear coefficient sums to one (up a+1−a, down 1/2+1/2), every Coulomb pair once. The same-spin subsystem is antisymmetric in its two electron spatial labels, independent of the third spectator; opposite-spin subsystem has full distinguishable tensor-product spatial domain. Thus H≥E_s_lower+2E_o_lower. Form inequalities lift with spectator identity and remain valid on fixed-spin three-electron antisymmetric space.

For exploratory positive core-projector dual penalties λ_{στ}(P_i+P_j) in each pair, P rank-r orthogonal one-body orbital projection, the exact global added occupation is Σ_σ[(nσ−1)λσσ+n_other λσ,other] dΓσ(P), with per-spin 0≤dΓσ(P)≤min(r,nσ). Subtracting the maximum preserves lower bound; independent per-spin penalties on opposite pair similarly yield the corresponding respective coefficients. In actual Li screen with P=1s rank1, same-spin λs and opposite λu,λd give maximum λs+λu+2λd. For Be symmetric 2+2, λs,λo give 2λs+4λo. Numerical screen allowed leaving fraction 1−b bare shell with exact Pauli sum, but selected b=1. Optimized Li same-spin penalty effectively cancels because low pair state occupies core; opposite penalties unnecessary near selected asymmetric share. **Selected certificate uses every λ=0**, avoiding unverified nonlocal projector residual. Core-penalty screen retained as exploratory and not a claimed source of selected gain.

## Exact separable exponential positivity pair floor

For any κ>0, u=r_ij≤r_i+r_j=s, and max_{s≥0} s exp(−κs)=1/(eκ). Hence 1/u≥1/s≥c exp(−κr_i)exp(−κr_j), c=(2718/1000)κ<eκ (exact Taylor sum lower for e). For q≥1/2, square completion gives
c f_i f_j ≥ c(qf_i−f_i²/2)+c(qf_j−f_j²/2)−c q²/2,
f=exp(−κr). Potential U=c(q f−f²/2) is nonnegative bounded. Thus pair lower comparison reduces to sum of central one-electron operators αh+U for appropriate kinetic weights α. Chosen separate kernels for same-spin floor and opposite-spin spectral gap; these apply to different actual pair operators, not double counted.

For one-electron αh+U, use hydrogenic radial reduced functions u_nl=r^(l+1) exp(−3r/n) L_{n−l−1}^{2l+1}(6r/n), known exact orthogonal eigenvalues −9α/(2n²). Fix l, compress onto first k=10 bound orbitals (not a restriction of final continuum space). Complement free Coulomb spectrum floor tail=−9α/[2(l+k+1)^2], including continuum starting 0. Since U≥0, complementary screened block is at least this tail. In nonnormalized basis with diagonal S, finite blocks A=S diag(free)+V, cross norm Gram B=W−V S⁻¹V, V=<U>, W=<U²>. For any T<tail, Schur lower A−T S−B/(tail−T) has negative index bounding full radial spectral dimension below T, by completing the square on complement. Exact rational moments of exponent-polynomial Laguerre functions; independent replayer uses SymPy associated Laguerre polynomials and exact LDL, not generator moment formula. l0 ground and second radial floors, l1 ground floor. All l≥1 radial forms dominate l1 by centrifugal monotonicity, global lowest l0; thus actual first and second one-electron eigenvalue floors are e0=l0 ground, e1=min(l0 second,l1 ground) including degeneracy. No omission of other angular states. Even if E1 floor below essential spectrum, count statement remains valid.

Same-spin pair: by Pauli, sum two distinct one-body orbital levels ≥e0+e1, hence E_s≥e0+e1−c q²/2 = −3.1747917888.
Opposite-spin pair: first excited spectral threshold ≥min(e1_up+e0_dn,e0_up+e1_dn)−c q²/2 = −2.353061008, so dimension below threshold at most one by tensor spectral decomposition. This is a true continuum gap lower, not inferred from approximate excited roots.

## Asymmetric correlated pair residual and Temple

For A_o with kinetic weights α=37/100 and β=1/2 and nuclear charge Z=3, use rotationally invariant polynomial Hylleraas trial ψ=e^(−ζs)P(s,t,u), s=r1+r2,t=r1−r2,u=r12, ζ=47/20, rational degree6 polynomial including odd t (essential for unequal coefficients). Functions are in operator domain: locally Lipschitz distances and polynomial-exponential factors; second derivatives have at worst 1/r_i or 1/u singularities, locally square-integrable in six-dimensional space; exponential decay at infinity. Coulomb multiplication likewise square integrable, standard H² domain via relative boundedness. No required exact cusp fit for residual finiteness.

Direct differential identity for rotational scalar F(r1,r2,u):
Δ1 F=F_r1r1+F_uu+2F_r1/r1+2F_u/u+(r1²+u²−r2²)/(r1 u) F_r1,u.
Δ2 analogous with labels exchanged. Multiply full A_oψ by D=r1r2u=(s²−t²)u/4 and exp(+ζs), gives polynomial Q. Generator derives through ∂r1=∂s+∂t, ∂r2=∂s−∂t with exponential log derivative; independent replayer derives directly in r1,r2,u coordinates then transforms to s,t,u. Exact Rayleigh E=∫P Q exp(−2ζs) / ∫D P² exp(−2ζs). Angular integration in spatial variables gives measure proportional r1r2u dr1 dr2 du, triangle domain |t|≤u≤s; common constants cancel. Independent norm/energy integration via perimetric x,y,z≥0, s=2x+y+z,t=y−z,u=y+z, D=(x+y)(x+z)(y+z), factorial monomial moments.

Centered residual norm uses ∫(Q−DE P)^2 exp(−2ζs)/D on that triangle domain, divided by norm. Odd t terms integrate exactly zero on symmetric domain even though trial itself asymmetric. For even t monomial s^i t^j u^k, substitute t=s b,u=s a with 0≤b≤a≤1 and integrate s factorial; angular factor 2∫_0^1 a^(k−1)∫_0^a b^j/(1−b²)db da reduces to rational plus ln2 and π². Independent replay uses exponent recurrence and different Machin/atanh interval series for constants; exact residual triple matches and independent tighter upper lies within saved upper.

Exact E_trial=−2.407311328677493... and variance upper .0006234242244049571...; E_trial < certified first excited threshold −2.353061008. Rank≤1 below threshold and trial below ensure isolated ground there. Kato–Temple ground lower E_o≥E_trial−variance/(E1_lower−E_trial) (all exact rational). Combined E_s+2E_o rounded downward to 10^-12 Ha. This is rigorously within full continuum fixed-spin three-electron space.

## Screen and negatives

Hydrogenic s-only two-electron Ritz proposal (not lower bounds) optimized pair kinetic shares and nonlocal core penalties: Li estimate ~−7.734, Be ~−16.463 vs prior −16.6250073. Be margin tiny and likely erased by angular correlation/rigorous error, so no Be proof selected; its actual official source and exact baseline bundled for comparison. Simple rational pair-separable density screen lost (Li ~−9.376, Be ~−18.929). Simple opposite-pair first-excited screen at a≈.65 failed because gap lower beneath trial; exact exp positivity kernel and more balanced a=.63 succeeded. Earlier a=.55,.58,.60,.62 trial and exact slot estimates retained with weaker combined gains, as well as λ dual numerical exploration. Ritz values never accepted as lower. Selected λ=0 intentionally; optional λ terms do not appear in final certificate. No other atom or named-basis row claimed.

Standalone Python standard library + SymPy independent replay (optional numerical proposals use SciPy/NumPy):
    sha256sum -c SHA256SUMS
    python replay.py
Exact source metadata, every selected one-electron slot, pair gap, correlated norm/energy/variance, exact final step and baseline verified.

**Comparator correction (independent audit):** listed −7.47798 is a VMC central value, not approximate coupled-cluster; the lowest listed VMC central value is −7.47807. No proof depends on these estimates.
