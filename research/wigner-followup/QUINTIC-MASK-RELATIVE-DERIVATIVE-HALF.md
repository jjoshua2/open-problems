# Wigner exact quintic cutoff derivative improvement (all scalar mask placements), source-only 2027-01-02

Prior polynomial F=A Sg−B SJSg, C product [0,1] scalar masks, S=C^4, uses absolute derivative multiplier |dS/dξ|≤(15/(2Δ)) C|dξ| from |χ'|≤15/(8Δ) and C^3≤C. This unnecessarily loses a squared transition factor. For one decreasing quintic χ(s)=1−10s³+15s⁴−6s⁵ on s=(ξ−ξ0)/Δ∈[0,1], set P=product of all other masks, C=χP. Exact derivative for this factor (others frozen in product rule):
|dS/dξ| = (4/Δ) χ³ P⁴ |χ_s'| = (4/Δ) C χ² P³ |χ_s'| ≤ (120/Δ) C χ² s²(1−s)².
At endpoints derivative zero, no division by C used; even C=0 equality remains valid. Since χ≥0 and χ decreasing, exact bound by rational cell cover on [0,1] using max s(1−s) at projection of1/2:
```python
from fractions import Fraction as F
def chi(s):return 1-10*s**3+15*s**4-6*s**5
n=1000; M=F(0); im=None
for i in range(n):
 a=F(i,n);b=F(i+1,n);m=max(a,min(b,F(1,2)))
 U=120*chi(a)**2*m*m*(1-m)**2
 if U>M:M,im=U,i
assert M<=F(15,4)
print('exact polynomial bound',n,im,'upper ceil 1e-6',-((-M*10**6).numerator//(-M*10**6).denominator))

```
Observed1000 cells, worst upper cell315 and ceil upper at1e−6=3737646; exact bound ≤15/4. Thus every individual scalar mask derivative cost may use 15/(4Δ) C rather than15/(2Δ) C, factor exactly1/2, irrespective of product of other masks and no target/configuration evaluation. General weak differentiability inherited. Applies to all four previously derived local LP mask derivative groups, and independent premium mask derivative terms using same quintic product, leaves raw-J derivative unchanged (there S frozen) and leaves global K_clip/baseline losses unchanged. This is an algebraic sharpened sufficient coefficient, not new physical or catalogue result. In particular the previously reviewed materiality vetoes applied to displayed larger coefficient; cannot automatically transfer them to this sharpened bound. No favorable complete regime asserted.
