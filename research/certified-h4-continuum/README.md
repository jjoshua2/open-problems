# Continuum rectangular four-proton lower bounds

Extend the chain electrostatic/Barta certificate to finite planar square and
rectangular nuclei with three-dimensional continuum electrons. No finite
orbital basis or discretized electron Hilbert space is assumed. The geometry
and benchmark total energies are pinned in metadata.json (Git blob SHA).
Hsheet square geometry and the rectangular molecular definitions come from
Genovese–Meninno–Sorella, JCP 150, 084102 (2019),
https://arxiv.org/abs/1905.06971 and the QMBL benchmark metadata. There is
no claim of identifying a phase, nor of the strongest known lower bound.

Use a normalized spherical shell or solid-ball charge smearing of radius a.
The smeared Coulomb kernel v is PSD and no larger than 1/r by Newton's theorem.
Reference point charge measure η = sum over fixed nuclei; completing the
positive charge square gives H >= sum_i[-Δ_i/2 - Σ_A h(r_iA/a)/r_iA] + C,
h=1-rv(r), h=0 outside 2a. For shell, h(t)=(1-t/2)^2, v(0)=1/a;
for solid ball h(t)=(2-t)^4(t²+8t+10)/160, v(0)=6/(5a).
C/N=-v(0)+(1/N) Σ_{A<B} h(R_AB/a)/R_AB. There are two pairs at
each side length and two at the diagonal length; this constant includes
nuclear repulsion, not just electronic energy.

Positive supersolution f=exp[-Σ_A g(r_A)] with
g'(r)=h(t)+β t(1-t/2)^2 for t=r/a≤2, and zero outside.
This matches the cusp g'(0)=1. Ground-state transform for compactly
supported smooth test functions proves the one-particle lower bound
−sup Q, where Q=0.5|Σ_A g'(r_A) u_A|² + Σ_A
[-h'(t)-β(1-t/2)(3-5t/2)]/(2a) inside support. The N-electron lower
is N times the one-particle bound plus C, without relying on spin statistics.
The proof includes the removable cusp by a full unit-vector norm bound.

By reflections the electron coordinate may be restricted to the positive
octant; the compact potential and derivatives vanish outside
[0,Rx/2+2a]×[0,Ry/2+2a]×[0,2a]. A dyadic box cover has a finite number
of boxes. Every split child covers its parent. The adaptive screening
may choose any subset to refine, but all discarded upper endpoints
remain in the final maximum; no point samples are used as a proof.
Primary rectangular.py bounds each component of the unit vectors using
monotonic box ratios. Alternate alternate.py uses a representative unit
vector at the cell center and the triangle inequality
|u(r)-u(c)|≤min(2,2|r-c|/|c|), with the singular center handled directly.
Both use outward binary64 interval operations; two distinct analytic
norm enclosures certify every reported energy. Conservative common floors
are rounded downward.

Baseline: split the kinetic equally over 4 nucleus terms and discard
electron repulsion. Each operator is 1/4 times a hydrogenic Z=4 operator;
4 electrons (two per spin) have lower sum -20 Ha total. Add exact nuclear
repulsion. This simple Pauli/united-atom floor is weaker than our compact
spatial bound. The known variational energies are only upper comparators.
No exact diagonalization or certified ground state is asserted.
