# One singlet to triplet crossing on the periodic 3×3 Hubbard cell

## Statement

Take four electrons on the 3×3 square torus, two up and two down. Use real nearest-neighbor hopping with matrix element −1 on each physical link in both directions, no twist and no other interaction except onsite repulsion. Write $H=T+UD$ with $D=\sum_r n_{r\uparrow}n_{r\downarrow}$. All energies below are totals. When the hopping magnitude is $t$, read $U$ as $U/t$ and energies as $E/t$.

For every $U>0$ there is precisely one change of ground-state sector. The crossing lies strictly inside
$$
3.74269746901 < U_c < 3.74269746902.
$$

* For $0<U<U_c$ the ground state in the balanced sector is unique, has spin 0 and total momentum $(0,0)$.
* For $U>U_c$ the four ground states in the balanced sector have spin 1, one at each $(\pm1,\pm1)$, in units of $2\pi/3$.
* At $U_c$ these five balanced-sector states coexist. Within the full four-electron space, each spin-1 level has three magnetic components. The zero-coupling point is excluded.
* The decrease in the one-sided ground-state expectations of **total** $D$ at this crossing is between 0.00538274766 and 0.00538275351. A mixture at the crossing need not have either limiting value.

This result describes a finite spectrum. It makes no thermodynamic phase claim. The exact scripts were developed and cross-checked in the same study. No external reviewer has certified them.

## Exact symmetry reduction

Use creation order up before down and ascending momentum within each species. The momentum coordinates run over $\mathbb Z_3^2$. A determinant for one spin is a sorted two-element subset. There are $36^2=1296$ product states. A single particle has kinetic energy −4, −1 or 2. The operator $V=9D$ moves one up momentum by $q$ and one down momentum by $-q$, summed over the nine values of $q$. Skip a collision and include the sign of restoring sorted order in each species. This follows by Fourier transforming the onsite repulsion. A π spin rotation about y exchanges the two lists with sign $(-1)^{2+2\cdot 2}=+1$. On the zero-magnetization component of a spin $S$ multiplet its eigenvalue is $(-1)^S$.

At fixed total momentum and spin-exchange parity $p$, use $|a,b\rangle+p|b,a\rangle$ for $a<b$, and a single $|a,a\rangle$ only in the even sector. The metric $W$ has diagonal 2 or 1. Each momentum has dimensions 74 even and 70 odd. Axis exchange and coordinate inversion give three momentum representatives with multiplicities 1, 4 and 4. [sectors.py](sectors.py) constructs the action matrices and checks $WV=V^T W$ and $V(V-9I)(V-18I)=0$, so $V$ is positive semidefinite in this metric.

[audit_fourier.py](audit_fourier.py) checks all 18 blocks directly against a separate construction of the site-basis operators. The one-spin Fourier columns are unnormalized two-particle minors. Their Gram matrix is $81I$. The two-spin product and parity combinations are therefore complete. Real and imaginary components are carried as two integers in the basis $1,z$ with $z^2+z+1=0$. The script verifies both intertwining identities on **all 1,296 columns**. The site operator has up to 16 hops per row. Entries of the Fourier columns and of the interaction blocks are explicitly bounded by 24 and 36. The 64-bit sums in this check are well within range.

## Only one low root per reduced problem

The bottom kinetic level is −10. All other kinetic levels are at least −7. For each sector, take every −10 basis vector. When there are two, use their difference and sum as separate seeds. Close each under $V$ and the spectral projectors of $T$. This is exact integer elimination. Every new integer column is processed in turn. Termination means the span is invariant under both operators. New pivots establish independence. The code checks orthogonality of the two closures at the same momentum and parity, and that each contains just one direction at −10. The closures exhaust that lowest kinetic eigenspace.

| Representative | Exchange | Reduced labels | Dimensions | Number of momenta |
|---|---|---|---|---|
| (0,0) | even | A, A2 | 10, 14 | 1 |
| (0,0) | odd | B, B2 | 20, 20 | 1 |
| (1,0) | even | X | 34 | 4 |
| (1,0) | odd | no −10 component | 0 | 4 |
| (1,1) | even | C | 34 | 4 |
| (1,1) | odd | Z | 37 | 4 |

The orthogonal complement has $T\ge -7$ and $UD\ge0$. By the min-max principle, each closure has at most one eigenvalue below −7. In a basis $B$ of such a closure, let $G=B^TWB$, $A_0=B^TWTB$, $C_0=B^TWVB$. For any $e<-7$ the determinant of $A_0+UC_0/9-eG$ is negative exactly when its lowest eigenvalue is below $e$, and positive exactly when it is above. Only positive denominators are cleared. Spin 2 cannot occur below −7. A fully polarized state must fill four distinct orbitals, whose kinetic sum is at least $-4-1-1-1=-7$. Spin invariance gives the same bound for its balanced partner. Thus even means singlet and odd means triplet at every energy used to decide the ground level.

## Ordering over the two unbounded ranges

With $x=U/(7+U)$ use the rational test energy $e_*=-10+P(x)/Q(x)$ where

$$
P=7000000x-2549743x^2+2452597x^3,
\qquad
Q=3000000-1802463x+1778151x^2+5117x^3.
$$

The coefficients were found numerically as a separator. They are verified as written with integer arithmetic. The code checks that $Q$ and $3Q-P$ stay positive on $[0,1]$, hence $e_*<-7$. For each reduced dimension $m$, form the polynomial

$$
p(x)=\det\left[9(1-x)\{Q(x)(A_0+10G)-P(x)G\}+7xQ(x)C_0\right].
$$

The matrix is the tested pencil times a positive scalar for $0<x<1$. Its determinant has degree at most $4m$. [proof.py](proof.py) evaluates it with pivoted fraction-free Bareiss determinants and interpolates from $4m+1$ integers using exact finite differences. It checks one extra evaluation independently of interpolation.

For $0<x\le h$, substitute $x=h z/(1+z)$ and clear the positive denominator $(1+z)^{4m}$ and the denominator of $h$. The signs follow from all nonzero coefficients having one sign and the last coefficient being nonzero, including the endpoint. Apply the same test to $p(1-x)$ at the other end.

* Through $U=3.73$ the sign is negative for A alone.
* From $U=3.76$ to every finite larger coupling the sign is negative for Z alone.

The leading zero count and number of nonzero coefficients on each interval are in [sector_certificate.json](sector_certificate.json). The excluded boundary $x=1$ corresponds to infinite coupling.

## Uniqueness in the central interval

All sector minima are nondecreasing concave functions of $U$, since each is the infimum of affine Rayleigh quotients with nonnegative slope. The exact determinant signs place A and Z below −9.12 at 3.76 and all competitors above −9.12 at 3.73. Throughout that interval only A and Z can win. Both are simple inside their reduced blocks.

Take $h=0.012$. A forward secant of A at 3.76 bounds its slope from below everywhere in the interval. A backward secant of Z at 3.73 bounds its slope from above there. The exact endpoint brackets yield

$$
E_A'(U)-E_Z'(U) \ge 0.0041686359 >0.
$$

The ordering reverses once. Exact sign brackets at 3.74269746901 and 3.74269746902 locate the crossing. The code uses a floating estimate only to propose endpoints. Every endpoint is accepted by an integer determinant sign. Repeating the secant argument with $h=10^{-7}$ on both sides of the narrow bracket gives the reported drop via the Hellmann-Feynman identity $E'(U)=\langle D\rangle$ on each simple branch.

## What E-131 was seeing

At $U=8$ the full ground energy lies in $(-8.6915352256154,-8.6915352256153)$ and the lowest even energy in $(-8.6526026316756,-8.6526026316755)$. The gap per site for any spin-exchange-even trial is at least 0.004325843771. E-131's 0.026 per site is a finite-step value. The older [tracker section 7.4](https://github.com/jjoshua2/open-problems/blob/5b2a354f4382d173992f5efe526b8d0e4f38af89/research/qmbl-tracker/physics.md) correctly diagnosed the symmetry obstruction. Its interpretation of the eight-step value as the limiting sector energy needs revision.

For a concrete real seed let $X$ be the determinant of the constant orbital and $2\cos(2\pi x/3)$, and define $Y$ by replacing $x$ with $y$. Use $X_\uparrow Y_\downarrow-Y_\uparrow X_\downarrow$. Each Fourier component belongs to a corner momentum with odd parity and kinetic energy −10. At each such momentum the low kinetic direction is one-dimensional. A state below −7 must overlap it. The symmetry-related closures have the same spectra. This unweighted odd seed therefore has ground overlap for every $U>U_c$. The corresponding singlet seed is the zero-momentum difference of the two axial combinations, including both sine and cosine terms, in [reproduce.py](reproduce.py). Its closure has dimension 10. In exact arithmetic these seeds reach their respective lowest levels within 36 and 9 steps, counting the unfiltered vector as step 0. The count refers to this small problem only.

Run the scripts with assertions enabled. The replay in the site basis is numerical and separate from the exact proof.
