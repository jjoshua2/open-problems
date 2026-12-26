# Sharper continuum H2 dispersion: exact rank-one spectral threshold, dipole residual, and limiting coefficient bracket

This is the reconstructed proof packet after cloud workspace reset. Previous local immutable archive SHA 67fa22e015ad9955d2d21ca25d32e0a099f8e9f31d112ccf07ec1b740ef67f05 was lost before upload. The mathematical witnesses, exact arithmetic and independent alternate replay have been rerun from reconstructed source and the SHA-verified parent archive. No claim that the reconstructed gzip bytes match the lost archive. Parent proof a982c0d05be343e524c76515f73dc461b5ca4da1/research/certified-h2-temple-and-uniform-dispersion/proof.tar.gz fetched from GitHub, Git blob 527df9e6327f554c78f367e90257c7caf443c694 and exact SHA256 1bded42d044b6870743a657b5904751c6e38b16433ad8a245d9c974a57060c62; full manifest passed. Parent source/prolate inputs unchanged.

Fixed-nucleus nonrelativistic continuum H2, one up and one down electron, nuclear repulsion retained. D(R)=-1-E_ground(R) relative to two exact neutral atomic energies -1/2 each, in Hartree total. Not equilibrium atomization, ionic-fragment thresholds, exact C6 or literature-novelty claim.

* Prior exact analytic explicit dipole trial SHA a3857351b3a4ebff4c9342fd323087f65ea39342c8f07a0f70513a8912c60219 certifies D(R)>=(2997570/500003)/R^6 >5.9951/R^6 for R>=10 and liminf R^6D>=6. 
* Sharper new rigorous finite constants: D<=339/R^6 for every R>=40; <=127/R^6 R>=50; <=57/R^6 R>=75; <=42/R^6 R>=100, 87.6-fold tighter than parent's 3680. 
* Asymptotically, 6<=liminf R^6D<=limsup R^6D<=16. This does not assert existence of the limit or exact C6 value. 
* Actual official R15 fixed continuum Hchain/chain_2_O_R15_none (Git blob 77e250eba936ea906cee3f46def79357d632c21e, pinned 8f93cdc52874c5da118c520485f6ce9b5d2eda16) new E lower -1.000051702270 versus registry -1.000201816426, upper binding 51.702270 microHa; prior deterministic upper -1.000000526696717 gives binding lower .526696717 microHa. Current prior exact ledger comparator in registry_rows.json. No additional finite registry rows for continuous R>=40 theorem.

## 1. Physical ground symmetry and spectral inputs

Full audited parent proof in PARENT_TEMPLE_PROOF.md. In fixed up/down representation the spatial wavefunction is defined on R^6 (antisymmetry restored with spins). One-body h=-Δ/2-1/rA-1/rB, H=h(1)+h(2)+1/d+1/R. Coulomb Friedrichs forms domain H¹. h0 lower and h1 rank<=2 below threshold, two opposite parity Rayleigh trials <h1, establish exact rank-two P1_true, one each parity. Set G=h1−h0>0. H>=2h0+G Q_true+1/R where Q_true=I-P1_true⊗P1_true. This constant minus finite-rank comparison bounds essential infimum >=2h0+G+1/R, strictly above -1 for all ranges used. Neutral product Rayleigh < -1 (negative exact direct W0 below), hence discrete ground. Schrödinger semigroup positivity improving gives unique positive ground invariant under electron swap and simultaneous inversion. Thus actual ground in both-even sector (no arbitrary symmetry restriction). True and approximate product projectors preserve these symmetries, rank two there (even-even and odd-odd). Second minmax in this sector controls Temple, including continuum.

Normalized atom orbitals A,B. S=e^-R(1+R+R²/3), K=<A|1/rA|B>=e^-R(1+R), J=<A|1/rB|A>=1/R−(1+1/R)e^-2R. Opposite parity normalized trials A±B have Rayleigh E±=-1/2−(J±K)/(1±S), both <h1. From spectral decomposition principal overlaps squared each >=1−eps with eps=(max E±−h0)/G. Product trial projector P=P1⊗P1 (P1 span A,B), angle defect squared <=D²=2eps−eps². For any normalized I∈P, ||Q_true I||²<=D². R15 h0=-.567,h1=-.3,eps=.0013 reverified exact rational prolate certificates including all m channels and finite Legendre tails via parent checker.

## 2. Improved exact minmax via ionic rank-one block

I normalized ionic vector A(1)A(2)+B(1)B(2) in approximate P and both-even sector. Exact d² moment (6+2 S M)/(1+S²)<7 where M=∫|x_mid|² A B=e^-R(R⁴/60+R³/4+5R²/4+3R+3), by prolate integration; diagonal d²=6, cross first moment zero. W=2a/(a²+d²)<=1/d, a=5/2. Weighted Cauchy gives W>=w|I><I| with w=2a/(a²+7)=5/(25/4+7)>3/8, as ||W^-1/2 I||²<=1/w. H>=2h0+1/R+G Q_true+w|I><I|. Full positive pair replaced once, no permanent charge assignment.

Write I=p+q, p=P_true I, q=Q_true I, actual defect e=||q||²<=D². Exclude one dimension in true product both-even space orthogonal to p (nonzero since D²<1). Remaining two-dimensional block in normalized p,q has matrix [[w(1-e), w sqrt(e(1-e))],[w sqrt(e(1-e)), G+w e]], complementary Q gap G. For e=0 diagonal w,G. Trace G+w constant and determinant G w(1-e), monotone. Smallest eigenvalue >= smallest root at e=D². Exact λ witness <=min(G,w), <=w(1−D²), and λ²−(G+w)λ+Gw(1−D²)>=0 ensures PSD for all e<=D² (second diag >=G). Max-min second threshold E1>=2h0+1/R+λ. Replaces previous fidelity weighted Cauchy penalty. R15 E1=-.802657333333... exact instead of -.835.

## 3. Leading dipole variance and rigorous remainder

Neutral ψ0=A(1)B(2), Ψ=(ψ0+ψswap)/sqrt(2+2S²). Both operator domain (exponential decay; Coulomb multipliers square integrable). Local u=x1−A,v=x2−B, r=|u|,s=|v|,t=r+s, Rvec=B−A. (H+1)ψ0=W_N ψ0 exactly with
 W_N=1/R+1/|Rvec+v−u|−1/|Rvec−u|−1/|Rvec+v|.
Mixed finite difference of Coulomb f(x)=1/|x|. Leading mixed Hessian term L=−u^T Hess(f)(Rvec)v; Hess diag(-1,-1,2)/R³. Independent isotropic 1s coordinates covariance identity, E L²=6/R⁶ exactly. For derivative of Hess in unit direction a rotate radial to z and a transverse to x, c=a_z, s=sqrt(1−c²):
 D_a Hess(f)=3/|x|⁴ [[c,0,s],[0,c,0],[s,0,-2c]].
Eigenvalues before factor3: c and (-c±sqrt(4+5c²))/2; max abs<=2. Thus derivative Hess norm<=6/|x|⁴. For interpolated displacement length≤αr+βs, integrate along segment from Rvec to norm bound 2[(R−αr−βs)^-3−R^-3]. Then integrate double mixed finite difference (t<R):
 |W_N−L| <= rs(2R−t)/(R(R−r)(R−s)(R−t))−2rs/R³
 <= rs t R^-4 (3−2t/R)/(1−t/R)^2.
The first rational term is exact double integral of the Hessian norm bound, and (R−r)(R−s)>=R(R−t). Define increasing F(x)=((3−2x)/(1−x)^2)^2. Minkowski near t≤T<R:
 near² <= (sqrt(6/R⁶)+sqrt(rem²))²,
 rem² <=(16/630)R^-8 ∫_0^T t^11 e^-2t F(t/R) dt.
Radial densities4r²e^-2r, beta integral ∫r⁴(t-r)⁴dr=t⁹/630. At R15 integrate exact gamma masses with monotone upper F over rational bins; independent finer replay. Far parent proof unchanged: p=e^-2T Σ_{k=0}⁵ (2T)^k/k!, collision spheres radius b, Ldist=R−b. 
 far²<=4[p/R²+3p/b²+(8b+b/2*(1+2Ldist+4Ldist²/3))*e^-2Ldist].
This follows inverse-square bound off b ball; nuclear local density <=e^-2Ldist/π and integral4πb; relative Coulomb collision density rho*rho(w)=e^-2w(1+2w+4w²/3)/(8π) decreasing (prolate proof verified independently), integral4πb. Drops tail indicator only in collision spheres, no excluded singular region.

Sym residual cross: g(x)=A(x)B(x) nonnegative, mass S, max e^-R/π. Overlap ∫g(x1)g(x2) W_AB W_BA, abs<=average of squares, swap gives same term. W_AB²<=4 sum squares. For each nonconstant denominator outside unit ball <=1, integral<=S²; inside ball inverse square integrated4π and max g gives4 S e^-R. Thus |cross|<=4[S²/R²+3S²+12S e^-R]. No factor 2 on direct residual. ||(H+1)Ψ||²=(direct residual²+real cross)/(1+S²)<=near²+far²+|cross|. Actual variance around μ no larger. 
Exact direct mean shift W0=−e^-2R(4R³+18R²−15R−24)/(24R), by Newton potential of rho, rho*rho. Exchange correction >=−2SK discarding positive terms; <=S²/R+S²+2S e^-R discarding negative nuclear attractions, electron inverse-distance inside ball integrated2π, max g. Signed bounds with denominator1+S²>=1 give μ_lo=−1+W0−2SK, μ_hi=−1+(1+1/R)S²+2S e^-R. Temple E>=μ_lo−res_upper/(E1−μ_hi). R15 T=13.5,b=3 selected among saved rational candidates: near9.771299e-6, far4.219889e-7, cross9.721375e-9 -> floor -1.000051702270 outward1e-12. Independent finer replay certifies higher floor, selected unchanged.

## 4. Uniform R>=R0, exact finite coefficients

IMS χA=cosθ,χB=sinθ, θ=0 below z=-a, π/2 above z=a, linear in between, a=kR with k=.13,.12,.11,.10 for R0=40,50,75,100 respectively. Lipschitz Σχ²=1. Opposite nucleus distance on support >=(1/2−k)R; half kinetic IMS penalty <=π²/(32k²R²)<10/(32k²R²). Define A=1/(1/2−k),B=10/(32k²), shift s(R)=A/R+B/R². h0=−.5−s(R), rank<=2 below h1=−.125−s(R) by codim≤2 orthogonality to χAφA,χBφB, then localized atomic trial orthogonal to atomic1s (hydrogen next threshold −1/8). G=3/8. Both E±≤−.5−.99/R via S≤R²e^-R,K≤2Re^-R,J≥1/R−2e^-2R,e^-R≤8!/R⁸, inequalities monotone proved at R0. eps≤(s(R)−.99/R)/G decreasing, exact rounded upper at R0. Ionic d²<7 via S≤R²e^-R,M≤R⁴e^-R,2*24²/R0²<1 from exp factorial. E1(R)>=−1−(2A−1)/R−2B/R²+λ(eps(R)), increasing R. Thus E1 floor computed at R0; essential threshold >-1 also follows.

Near T=R/2, use 50-bin increasing step majorant F(x) across [0,.5], constant beyond. Gamma shape12 rate2 survival Q12(2xR) decreasing in R, value at R0. Expectation bound F(x1)+Σ[F(x_{j+1})−F(x_j)] Q12(2x_jR0); multiply (16/630)*11!/2^12=495/2 to obtain rem_const/R⁸. Exact outward sqrt near scaled <=(sqrt6+sqrt(rem_const)/R0)². Independent 100-bin finer proof. Tail T=R/2,b=R/4,Ldist=3R/4, p<=3R⁵ e^-R, collision polynomial <=R², 8R<=R³/2. R⁶ far<=588R⁹e^-R+R⁹e^-3R/2. R⁶ exchange<=16R¹⁰e^-2R. All decreasing R>=40. Mean lo>=−1−5R³e^-2R, hi<=−1+2R⁴e^-2R. R⁶ D upper coefficient computed at R0 for each monotone term, exact exponential and outward rounding integral. Independent refined gamma and collision checks below same rounded coefficients.

## 5. Asymptotic limiting coefficient interval

Fix k=1/10 and let R→∞ in the exact formulas. h0→−.5, G=3/8, eps→0,D²→0, w>G fixed; exact small-block root λ→G. Thus liminf second threshold ≥−1+3/8. Mean bounds exponentially approach -1, R⁶(-1−μ_lo)→0. Near T=R/2, F≤64 gives rem²≤(495/2)*64/R⁸, limsup R⁶ near²≤6. Both scaled tail and exchange cross vanish exponentially. Temple implies limsup R⁶D≤6/(3/8)=16. Prior exact dipole trial liminf≥6. No assumption of exact C6 or convergent energy expansion.

## Replay

python uniform.py; python point.py; python independent.py. First uses exact Fraction standard library; latter two need SymPy. Independent checker uses alternate positive-exponential reciprocal Taylor, finer gamma integrals, direct hydrogen overlap/convolution integrals, rank/point source replay. Log files show all exact checks passed following reconstruction. All inputs licensed with QMBL license. Parent exact archive preserved externally; no publication or registry edits by proof author. 
