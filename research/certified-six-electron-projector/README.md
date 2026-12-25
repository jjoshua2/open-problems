# Six-electron Li2 continuum lower from rank-two core occupation and all-pair compression

Two actual official Li2 geometries, neutral continuum all-electron, three up and three down, exactly pinned QMBL sources (commit 8f93cdc52874c5da118c520485f6ce9b5d2eda16 and original Apache license).
* Molecule/Li2-R5.05086_q0_s0_none, R=5.050859985737498 Bohr (original source two symmetric centers), new total lower −22.296622299579 vs previous −29.09302915785427.
* Molecule/Li2-R5.051_q0_s0_none, R=5.051 Bohr, new total lower −22.305194379797 vs previous −29.09263314577515.

Exact storage/per-electron values and prior immutable proof references in registry_rows.json and baseline.json. Both close ~48% of previous gaps to listed variational estimates near −14.99. They are closely related geometries, **not independent evidence on different chemical systems**, not approximate upper improvements and not literature record claims. Important method transfer from rank-one LiH is the proof for degeneracy/occupation of two core orbitals and retention of same-spin interaction.

## One-body core rank

SPECTRAL_THEOREM.md gives the prolate Sturm negative-index, form domains and exact Legendre finite-tail Schur proof. For each actual geometry independent rational replay gives h>=h0=−5.0944, at most two one-body states below h1=−2.0, and one exact even and one exact odd m=0 trial below h1. They occupy mutually orthogonal reflection-invariant sectors; rank bound implies exactly two low states, precisely one in each. No claim about a nondegenerate ground gap inside the nearly degenerate core.

Let P be rank-two exact core projection; G=h1−h0. Then h>=h1−GP. In either spin wedge³, dΓ(P) is the number of core orbitals occupied, eigenvalues 0,1,2. Full-occupation projection Π equals product of the occupation projections for the two mutually orthogonal low orbitals. Thus dΓ(h)>=2h0+h1 +G(I−Π): losing one or two core orbitals costs at least G. For both spin sectors h_sum>=4h0+2h1+G(I−P_occ), P_occ=Π_up⊗Π_dn.

For each core parity, normalized trial chi_j has squared fidelity >=1−eps_j with eps_j=(E_chi_j−h0)/G, by the same spectral estimate as rank one in that invariant sector. On wedge³ the norm difference of single-orbital occupation projectors equals or is bounded by the one-particle projection difference <=sqrt(eps_j): decompose by occupation (zero, one, two) of span{actual core orbital,trial}; at one occupation it is two-dimensional rotation tensored with exterior spectator, at zero and two both occupation projectors coincide. For rank-two full occupation, product expansion bounds difference by sum of both sqrt(eps_j). The two spin tensor product expansion gives D=2 sum_j sqrt(eps_j). Thus h_sum>=4h0+2h1+G(I−P_chi)−GD for trial full core projection P_chi.

## Positive separable full pair kernel

Triangle relative to midpoint gives r_ij<=R(xi_i+xi_j)/2. Hence W_ij=sum_k w_k f_k(i)f_k(j)<=1/r_ij using f=exp(−t xi), quadrature of 2/R times Laplace integral 1/(xi_i+xi_j). Three finite intervals with midpoint±bh nodes, b=288675/10^6, equal h/2 weights, are lower quadrature by termwise cosh expansion: (2b)^2<=1/3 and 3^k>=2k+1. Tail dropped. All scalar features nonnegative ≤1, weights total 2T/R. Nuclear-center A feature also tested using s=r_iA+r_jA and unscaled 1/s Laplace; it lacks parity convenience so only opposite-spin pair interactions retained in those variants.

Compression onto both trial core orbitals fully occupied within each spin:
* One-body dΓ(f) compression = (μ_even+μ_odd)I plus positive valence block, μ_j=<chi_j|f|chi_j>. Opposite-spin pair sum is tensor product of these one-body operators; compressed lower is (μ_even+μ_odd)^2.
* Same-spin two-body operator f(1)f(2) restricted to antisymmetry is positive (restriction of f tensor f, commutes swap). Its dΓ_two lift compressed onto full-core occupied space consists of (i) core-core scalar <chi_even wedge chi_odd|f tensor f|...> = μ_even μ_odd−|<chi_even|f|chi_odd>|², (ii) positive core-valence one-body operator obtained by partial contraction of f tensor f on core∧valence subspace, and (iii) positive valence-valence operator (zero for one valence electron). Terms changing number of core occupations, or replacing a core orbital by the other and duplicating one, vanish after compression. More explicitly for a valence vector v⊥core, the cross scalar sum is Σ_j <chi_j∧v|f tensor f|chi_j∧v>≥0; polarizing this quadratic form yields the positive core-valence operator. The trial core pair is parity even/odd, and the xi feature is reflection invariant, so the exchange matrix element is exactly zero. Both spins thus contribute an additional 2 μ_even μ_odd. This does not assume valence parity or orbital wavefunction beyond orthogonality to occupied core.
* All 15 unordered pairs counted once, 9 opposite and 6 same-spin. W total bounded 0<=W<=M with M=15 sum_k w_k and P_chi W P_chi>=p P_chi, p=sum_k w_k[(μ_even+μ_odd)^2+2 μ_even μ_odd]. Opposite-only 9-pair choices have p omitting the second term and M=9 sum weights. All p moments use exact lower endpoints.

## Spectral projection penalty and Schur lower

For normalized psi write x=||P_chi psi||, y=||Q psi||, x²+y²=1. Positivity and compression yield sqrt(p)x <= ||sqrt(W)psi|| + sqrt(M)y. If sqrt(p)x>=sqrt(M)y, G y²+||sqrt(W)psi||² >= p x²+(G+M)y²−2sqrt(pM)xy, bounded below by its 2x2 smallest eigenvalue λ=(p+G+M−sqrt((G+M−p)^2+4pM))/2. Otherwise energy>=G y²>Gp/(M+p)>=λ (evaluate matrix on boundary); p=0 trivial. The full continuum energy including nuclear 9/R therefore >=4h0+2h1+9/R+max(0,λ−GD), the max justified also by all pair potentials positive. All sqrt bounds outward rational and final total rounded downward at 1e−12.

## Reproducibility and failures

Exact polynomial-exponential trial and quadrature moment proof is identical to the earlier one-body prolate and LiH packets; here two independent parity trial norms, energies and all feature moments are replayed. Python standard library plus SymPy for exact spectral polynomial arithmetic. Optional numerical witness generation requires SciPy/NumPy; these are not needed to replay.
    sha256sum -c SHA256SUMS
    python replay.py

All selected spectral/source/feature/final arithmetic independently replayed. Both select xi kernel T=0.5, all 15 pairs; 18 choices per geometry retained, opposing or same-spin variants, weaker nuclear-center or opposite-only alternatives. Spectral rank thresholds −1.75 to −1.9 failed and are recorded. Initial grid margin .00005 was insufficient for exact Bernstein certification at some thresholds; failed_rank_margin_00005.log retained. Broader rank-threshold screen at .01 margin still failed near −1.75 through −1.9; −2 succeeds. Numerical heteronuclear screening is exploratory, not a certified claim in this archive.
