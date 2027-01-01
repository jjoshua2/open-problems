# Wigner two-scale Gaussian contrast yields positive retained-annulus occupancy gate

Independent source-only continuation of conditional annular lemma d439243786b98f9def1a84000c5505c932112f6d1efdf0b32adf0ebd2ca1a96c, directly weighted Gaussian subset e7597fe8..., retained-disk tensor tail fca93609..., pinned RIGIDITY Git3d213c83..., FORCE e0ee9e7c.... This is a distinct radial criterion that does NOT use crude far Gaussian disk cap or need its subtraction. One fixed illustrative non-catalogue annulus and t interval is certified by exact rational transcendental bounds, no parameter sweep, no actual catalogue/physical target. Independent review required.

## 1. Two scales cancel outer neighbors by sign

Thin close tags C as before with σ<1, p_C≤K_cD. At retained tag i let n_i count retained neighbors with σ a<r<λ a, λ>σ; all retained off-origin neighbors satisfy s=r²/a²>σ². Put c_t=e^(-t λ²), and define contrast in retained Gaussian row

Z_i(t)=y_i^ret(2t)−c_t y_i^ret(t)=Σ_ret e^(-ts)(e^(-ts)−e^(-tλ²)).

Every outer neighbor s≥λ² contributes nonpositive, so it needs no individual upper or packing bound. On σ²≤s<λ² the summand is positive and decreasing in s, since its derivative is −t e^(-ts)(2e^(-ts)−e^(-tλ²))<0. Thus if n_i≤n0−1,

Z_i(t) ≤ (n0−1)[e^(-2tσ²)−e^(-t(λ²+σ²))].

Compare to the triangular contrast M(t)=m(2t)−c_t m(t). A fixed compact interval J with pointwise gap M(t) minus the displayed bound ≥g_*>0 is a direct positive radial occupancy gate. This contrasts two Gaussian scales rather than crudely upper-bounding all far positive Gaussian terms, so the far packing inflation disappears. It also makes negative far terms explicit, avoiding sign errors.

## 2. Exact positive fixed gate

Choose exact illustrative non-catalogue σ=39/40, λ=6/5, n0=5, J=[3,301/100]. Here σ²=1521/1600, λ²=36/25. Pinned RIGIDITY §3 gives 0≤m(t)−6e^-t≤64 e^-3t for t≥3 (its geometric shell proof requires e^-t≤.1, certainly true). Consequently

M(t)≥6e^-2t(1−e^(-t(λ²−1)))−64 e^(-t(λ²+3)).

Use t0=3,t1=301/100. Over all t∈J the first positive term is ≥6e^(-2t1)(1−e^(-t0(λ²−1))), the subtracted tail ≤64e^(-t0(λ²+3)), and deficient inner upper ≤4[e^(-2t0σ²)−e^(-t1(λ²+σ²))]. The following exact rational bounds suffice: first>10683/10^6, tail<106/10^6, inner4<10335/10^6, hence gap>242/10^6>1/5000. Reproduction (Python Fraction, no floating decisions; these four fixed generic comparisons executed exact and PASS):

    from fractions import Fraction as F
    s,l,t0,t1=F(39,40)**2,F(6,5)**2,F(3),F(301,100)
    def expneg(x):
        q=S=F(1)
        for k in range(1,65):
            q=q*x/k; S+=q
        q=q*x/65
        tail=q/(1-x/66)
        return 1/(S+tail),1/S
    first=6*expneg(2*t1)[0]*(1-expneg(t0*(l-1))[1])
    tail=64*expneg(t0*(l+3))[1]
    inner=4*(expneg(2*t0*s)[1]-expneg(t1*(l+s))[0])
    assert first>F(10683,10**6)
    assert tail<F(106,10**6)
    assert inner<F(10335,10**6)
    assert first-tail-inner>F(1,5000)

Proof expneg: truncate positive e^x series through n=64, then terms from65 have ratio≤x/66<1 for all five exact arguments (max333/25=13.32), so S≤e^x≤S+q65/(1−x/66), reciprocals bound e^-x. Approximate readable gap .000243871 but strict rational lower above is the claim. No lattice shell numerical sum beyond cited bound, no catalogue parameter, no target.

## 3. Integrate actual occupancy defect, including removed close labels

Take B retained tags with n_i≤4, p_B=|B|/N. Full actual row contrast includes close neighbors, whose contrast ≤ y_i^C(2t), since their second term subtracted. Thus for t∈J,

p_B g_* ≤ −e_B(2t)+c_t e_B(t)+N^-1 Σ_{i∈B}y_i^C(2t).

Replace first/second terms by absolute values and c_t≤1; last term bounded by overline y^C(2t). Reverse periodic incidence including images to sum y_j(2t) over j∈C (off-origin own translates symmetric as usual). Weighted arbitrary-subset lemma with f1=1_J and f2=(1/2)1_{2J} (substitute u=2t) gives respective α1,β1 and α2,β2. Put M2=(1/2)∫_{2J}m(u)du. Then

p_B g_* |J| ≤ [α1+2α2+K_c M2+β2√K_c]D +(β1+β2)√(p_B D).

The α,β exact formulas in earlier lemma, finite because both compact intervals separated from0. With fixed margin g_* |J|=1/500000, explicit K_count=K(α1+2α2+K_c M2+β2√K_c,β1+β2,1/500000) bounds p_B≤K_count D. Add p_C≤K_cD for all tags. This bound applies to periodic lift counts, including labels with own-image repetitions, and does not require unweighted mean full inverse-cube convergence. Same state expectation. No K_epsilon or regular-patch K_deg used. A coarse bound on M2 and beta integrals from m(t)≤4/t+2√π/√t is sufficient if finite explicit algebra is desired. This is a positive retained-intermediate-annulus occupancy theorem, not merely a conditional gate.

## 4. Angular consequence and exact limitations

For these parameters, previous angle packing lemma has sin²(δ/2)=[σ²−(λ−σ)²]/(4λ²)=5/32, cosδ=11/16, sinδ=3√15/16>7/10. Also δ>4/5 since alternating cosine lower 1−(4/5)²/2+(4/5)^4/24−(4/5)^6/720 >11/16. With n≥5, angular arc exclusion gives min eigenvalue of weighted retained P_ann at least L^-3 max(0,5−(2π−5δ)/sinδ) > L^-3 (85/49)>0, using 2π<44/7. Combine with exact subharmonic weighted annulus disk subtraction of d4392437... to obtain a directly angular good-tag estimate and linear-D failure term, no full graph development. This solve is narrower than proving isotropic near shell: n≥5 on radius1.2a retained annulus, not six neighbors exactly or phase order.

Finite materiality remains poor. This fixed σ=.975 forces the prior crude close-test scale J_c high: J_c=60 is sufficient because (1−σ²)60−σ²=3219/1600>2>log7, and J_c≥11. For J_c=60 its close gap g_c<e^(-61σ²)<2^-57, β_c²>1, so conservative K_c>2^114. Thus replacing strict K_epsilon by this particular explicit contrast/close constant does not immediately make a finite record possible. The annular cap subtraction also loses substantial width w=(1.2−.975)a=.225a; positive occupancy and positive angular minimum do not imply positive net improvement of the prior crude cap bound. Do not optimize a known-failing finite patch formula merely because the occupation theorem now exists.

Promising next direction: contrast tests can be chosen for weighted annular tensor occupancy without any positive far Gaussian cap (and possibly for higher shells via signed multi-scale filters). A materially sharper close-label charge or direct weighted close-edge exclusion is now needed to reduce the high σ penalty. Separately, the signed-patch descent defect K_deg obstruction is unaffected by this occupancy theorem; a new direct weighted signed metric is necessary for finite energy. No phase, coefficient record, or new target calculation.
