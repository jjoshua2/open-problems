# Reweighted six-site Bose–Hubbard rigorous finite lower bounds

Supersedes all eight floors in [the earlier certificate](https://github.com/jjoshua2/open-problems/tree/b7c0199f75c6076c71e00b6b3e1fa87cb0f351db/research/certified-bose-hubbard-finite), which is retained. Same unit-filled repulsive square periodic Bose–Hubbard Hamiltonian, physical t=1, U/2 onsite. These are lower bounds, not variational upper states or accepted leaderboard values. No novelty claim relative to all literature.

## Exact operator coverage

For every translated open 2×3 rectangle and its 90° rotation, take half of each local operator. The four leg hops have magnitude 1170/4000, the two outside rungs 1080/4000 and the middle rung 1160/4000. Thus each global hopping magnitude is (4×1170+2×1080+1160)/8000 = 1. The corners have onsite U×3/40, middle sites U/10; 4×3U/40 + 2×U/10 = U/2. The local chemical shift −μ(n−6) cancels exactly under global unit filling. The checker enumerates every physical bond and site in both orientations on the five actual finite tori.

## Integer matrix proof and unrestricted occupations

In any local n-particle occupation sector the real symmetric hopping matrix has nonpositive off-diagonal elements. Use positive vector v(s)=F(s)/sqrt(∏ s_i!) for the integer weights F in the witness. The ratio of a directed hop is s_q F(s+e_p−e_q)/F(s). Multiply row inequalities by 100000 F(s): every integer row must be nonnegative. Positive diagonal congruence gives a symmetric diagonally dominant matrix with nonnegative diagonal and off-diagonal nonpositive elements, hence PSD. Reflection is only an encoding; every expanded row is checked.

For the analytic large-occupation tail, a positive one-body vector with corners 1 and middle sites 29/20 bounds the hopping norm by 0.695 through exact row inequalities; kinetic energy is at least −0.695 n. Completing the square and weighted Cauchy gives potential ≥ 3U(n−3)^2/220 − U/8. With u=10U and m=1000μ, multiply the lower polynomial including shift by 1,100,000 to obtain Q(n)=1500u(n−3)^2−13750u−764500n−1100m(n−6). Verify Q(n0)≥11b and Q'(n0)≥0; positive curvature then proves every remaining occupation sector is bounded by b/100000. No physical cutoff.

## Replay and interpretation

Run `python3 verify.py` here. Data include all three witness JSON files and pinned official metadata copied verbatim from the earlier archive; bounds.json records old and new exact floors, source IDs, and reference VMC comparisons. Independent BigInt replay checked 30,394 rows, five tails, and exact finite weighted geometry, receipt included. At U=16.8 an exploratory n=6 screen improved from −0.917570 to −0.906846 by balancing hopping, then −0.892923 by reweighting onsite, then −0.891096 with the final hopping tweak. This numerical screen is motivation, not a global optimum or proof of a phase. The exact finite floors are −1.77664, −0.94163, −0.89111, −0.87926, −0.73182 at U/t=8.5,16,16.8,17,20 respectively. They tighten the eight earlier bounds by 0.02321–0.03332 t/site at unchanged cluster size.
