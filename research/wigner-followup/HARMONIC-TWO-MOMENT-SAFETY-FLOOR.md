# Explicit harmonic-trace lower coefficient above 0.721 Ha/e

**Result:** Conditional on the independently reviewed [matrix-block harmonic-trace dilute-limit theorem](https://github.com/jjoshua2/open-problems/blob/cc2c184077f6652f66526cc41743501ade55e01d/research/wigner-followup/PRIMARY-GN-MATRIX-BLOCK-HARMONIC-TRACE-DILUTE-LOWER.md), the asymptotic lower coefficient multiplying r_s^-3/2 exceeds 0.721 Ha/e. This is a strict lower bound on the theorem's harmonic trace, not an equality claim, a finite-density bound, or a new leaderboard record. The theorem retains the cited primary Gaussian comparison as an input.

- In the theorem's density-one triangular coordinates, let T=Σ|p|^-3 and V=Σ|p|^-6 over all nonzero lattice vectors. The matrix Fourier coefficients of the symbol are (T/2)I at zero by sixfold symmetry, and −H(p) otherwise (writing the cosine sum over both ±p). H(p) has eigenvalues 2/|p|³ and −1/|p|³. Parseval therefore gives M2=∫tr ℋ(k)^2 dk = T²/2+5V. The first moment is M1=∫tr ℋ=T. Absolute summability justifies matrix Parseval with the BZ's normalized measure. In that measure combined with counting its two nonnegative eigenvalues x, Hölder applied to x=(sqrt x)^(2/3)(x²)^(1/3) gives J=∫tr sqrt ℋ≥T^(3/2)/sqrt(T²/2+5V). The physical lower coefficient is J/(2π^(3/4)). Its squared moment bound is increasing in T and decreasing in V. No floating arithmetical assumption.
- Reproduce the directed lattice sums: write q=m²+mn+n², h=max(|m|,|n|,|m+n|). The hexagonal shell h=k has 6k lattice points with 3k²/4≤q≤k². At density one |p|=a sqrt q, a=(4/3)^(1/4). For T use a^-3>8059/10000 (verify fourth powers) and all 7,056 nonzero points h≤48. With S=10^12 accumulate floor(sqrt(floor(S²/q³))) by integer square root. Numerator sum 10869237502584 gives a lower for the inner sum after division by S. For h>48, q≤h² and Σ_{k>48}6/k²≥6/49, so T>(8059/10000)(10869237502584/S+6/49)>8858/1000.
- For V use a^-6<65/100 and all 60 nonzero points h≤4. Sum ceil(S/q³), integer result 6369587157264, then divide by S. From q≥3h²/4, the outside contribution before scaling is ≤6(4/3)^3 Σ_{k>4}k^-5≤6(4/3)^3/(4·4^4); adding it gives V<83/20. Use π^(3/2)<(22/7)(1773/1000). I checked the final exact integer cross-multiplication: 194609958119360000000000 > 194600281750792283520000 for the strict squared comparison against (721/1000)². The margin is narrow at that deliberately coarse decimal threshold, so retain exact inequalities rather than floating printouts. No band sampling, trig values, fit or finite-system solve.
- The primary historical comparison is the [Bonsall–Maradudin harmonic phonon calculation](https://journals.aps.org/prb/abstract/10.1103/PhysRevB.15.1959), not an independent many-body upper certificate. If the full integral replay is stronger, prioritize it for reporting; this moment approach remains a compact analytic cross-check and a quick alternative for future lattice spectra.

#

## Independent mathematical review

PASS exact supplied analytic safety-floor argument, conditional on separately proved matrix-block harmonic-trace theorem (candidate SHA 4df364eb2bff83ca2e586a842b4f387a60a41a29a641f735e2fd9671fc9d18a0, independent review b67e41dab5474cf98d459c6d22b2c7f59df9e8421bfec0f751c3568cd5dd9406, published at cc2c184077f6652f66526cc41743501ade55e01d research/wigner-followup/PRIMARY-GN-MATRIX-BLOCK-HARMONIC-TRACE-DILUTE-LOWER.md). Reviewed the supplied two-moment proof. No other reviewer result read. Only reproduced supplied small integer/rational sums, not a BZ quadrature, finite target, physical numerical calculation, or new lattice parameter scan.

1. In density-one triangular lattice A, primitive basis length a with area a²√3/2=1, hence a=(4/3)^(1/4). H(p)=(3uu^T−I)/|p|³, trace |p|^-3, eigenvalues 2/|p|³ and −1/|p|³. The source symbol is ℋ(k)=Σ_{p≠0} H(p)(1−cos 2πk·p), with both signs included. By even H, cosine sum equals sum H(p)e^{2πik·p} (no extra factor 1/2 because ±p both included). Sixfold invariance, absolute convergence, symmetry and trace T imply zero Fourier coefficient (T/2)I; nonzero Fourier coefficients −H(p). Matrix Parseval for self-adjoint symbol gives ∫ tr ℋ² = Σ Frobenius-square of coefficients; normalized reciprocal cell measure, no area factor. Thus M1=T and M2=T²/2+5V, V=Σ |p|^-6. Exact positivity of symbol is inherited proved.
2. Use measure dk/|BZ| times counting eigenvalues x≥0. Hölder exponents 3/2 and3 on x=(sqrt x)^(2/3)(x²)^(1/3): T≤J^(2/3)M2^(1/3); hence J≥T^(3/2)/sqrt(T²/2+5V). No factor from total spectral measure2 because direct integral Hölder. Squared physical lower coefficient ≥T³/[4π^(3/2)(T²/2+5V)]. For T>0,V>0 ratio increases strictly with T (derivative numerator T²(T²/2+15V)>0) and decreases with V. Physical coefficient units use source r_s^-3/2 and π normalization, no conversion to energy at fixed density.
3. Hex h=max(|m|,|n|,|m+n|). h≤k contains 3k(k+1)+1 points (sum segment lengths 2k+1−|m| for |m|≤k); shell difference6k. q=m²+mn+n² invariant under hex symmetries, enough one side m=k,−k≤n≤0: q=3k²/4+(n+k/2)²∈[3k²/4,k²]. With S=10^12, floor sqrt(floor(S²/q³)) is exact floor(S/q^(3/2)) by integer monotonicity; ceil(S/q³) exact integer upper. Independently reproduced supplied 7056 nonzero h≤48 terms yielding 10869237502584, and 60 h≤4 terms yielding6369587157264; each shell count and interval verified. a^-3=(3/4)^(3/4)>8059/10000 by fourth-power integer comparison, a^-6=(3/4)^(3/2)<65/100 by squaring. Lower T tail uses q≤k², term shell≥6/k²; Σ_{k=49}∞ k^-2≥∫_49∞ x^-2 dx=1/49. Upper V tail uses q≥3k²/4, shell≤6(4/3)^3 k^-5; Σ_{k=5}∞ k^-5≤∫_4∞ x^-5 dx=1/(4·4^4). Thus exact T lower 542564758329112293/61250000000000000>8858/1000, exact V upper46679168587493/11250000000000<83/20. All directions correct.
4. Classical π<22/7, sqrtπ<1773/1000 because that square exceeds22/7. Substitute strict T0=8858/1000,V0=83/20, π^(3/2) upper (22/7)(1773/1000). Exact squared bound exceeds 608156119123/1169830545246; subtract exact (721/1000)^2=519841/1000000 gives positive 15119325887057/584915272623000000. Consequently physical harmonic-trace lower coefficient strictly >.721 Ha/e in front of r_s^-3/2, without a BZ evaluation or equality assumption. This statement is asymptotic lower theorem corollary only, non-finite-density, no crystallization proof, no matching upper, no physical exact coefficient. A finite-lattice target or full integral computation would require separate scope/review.

Independent receipt arithmetic: stdlib Fraction and isqrt, enumerated only the two fixed small hex shell sums in supplied argument and exact strict inequalities; native exit 0, 0.0274s measured tool wall, no generator/optimizer, no numerical lattice target beyond this prescribed rational proof verification.


## Independent root arithmetic replay

The fixed sums were reproduced independently using Python's exact integer square root and rational arithmetic. Native exit 0. Script:

```python
from math import isqrt
from fractions import Fraction as F
S=10**12
def terms(K):
    for m in range(-K,K+1):
        for n in range(-K,K+1):
            h=max(abs(m),abs(n),abs(m+n))
            if 0<h<=K:
                q=m*m+m*n+n*n
                assert 3*h*h<=4*q<=4*h*h
                yield q
qs=list(terms(48)); vs=list(terms(4))
assert len(qs)==7056 and len(vs)==60
s1=sum(isqrt(S*S//q**3) for q in qs)
s2=sum((S+q**3-1)//q**3 for q in vs)
assert F(8059,10000)**4<F(3,4)**3
assert F(65,100)**2>F(3,4)**3
T=F(8059,10000)*(F(s1,S)+F(6,49))
V=F(65,100)*(F(s2,S)+6*F(4,3)**3/F(4*4**4))
assert T>F(8858,1000) and V<F(83,20)
t,v=F(8858,1000),F(83,20)
assert F(1773,1000)**2>F(22,7)
bound=t**3/(4*F(22,7)*F(1773,1000)*(t*t/2+5*v))
margin=bound-F(721,1000)**2
assert margin>0
print(s1,s2,T,V,bound,margin)
```

Exact output: `10869237502584 6369587157264 542564758329112293/61250000000000000 46679168587493/11250000000000 608156119123/1169830545246 15119325887057/584915272623000000`.

## Cross-agent reconciliation

The independently replayed [full harmonic integral enclosure](../spin-phonon/phonons/INTEGRATION-REVIEW.md) bounds exactly the same density-one triangular Hessian symbol and physical factor between 0.810214387 and 0.817203419 Ha/e. In combination with the independently reviewed matrix-block lower theorem, this supplies a stronger asymptotic lower coefficient than the two-moment safety floor. The compact moment bound remains a distinct, inexpensive analytic cross-check, not a new/disjoint energy claim. The separate [matching upper/lower limit argument](../spin-phonon/phonons/THEOREM.md) retains its stated compatibility and square sequence assumptions; its many-body theorem is not established by numerical integration alone. No finite-density conclusion.

The matching limit theorem has its [original independent review](../spin-phonon/phonons/REVIEW.md) and now a [second independent mathematical review](../spin-phonon/phonons/SECOND-INDEPENDENT-MATCHING-LIMIT-REVIEW.md), both PASS conditional on the cited primary/local inputs. Thus in the specific compatible-period or square N/ell→∞ equality regimes, the asymptotic coefficient itself lies in the independently enclosed interval. The theorem and numerical enclosure are separate results.
