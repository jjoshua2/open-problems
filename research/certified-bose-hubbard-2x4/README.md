# Exact eight-site weighted 2×4 Bose–Hubbard lower certificate

Same eight official finite unit-filled repulsive square periodic cells as [BOSE-23R](https://github.com/jjoshua2/open-problems/tree/25cecd0d44b939eddbc7104476d3f23fe9d7af4f/research/certified-bose-hubbard-reweighted). All eight prior floors improve, without claiming an official lower-bound category, new upper variational record or a phase transition. U/t=8.5,16,16.8,17,20 floors are −1.750,−.902,−.851,−.841,−.698 respectively in physical t/site.

## Global exact decomposition
Average all translations of the open 2×4 rectangle and its rotation, half each. All ten internal hopping weights are 1/5. Each actual physical edge receives ten before the average, giving unit hopping. End-column sites carry U/20 times n(n−1), middle-column sites 3U/40. Both orientations and all translations give U/2 onsite. The local −μ(n−8) cancels in the fixed unit-filled sector. The finite geometries and metadata are independently checked for L=8,10,12,16,20.

## Local PSD proof and occupation tail
For fixed local total n, set positive test component v(s)=F(s)/sqrt(∏ s_i!), F(s) positive integer. Off-diagonal hopping ratio is −(1/5)s_q F(s+e_p−e_q)/F(s) for each directed hop. The scaled row inequalities are exact integers (units 1/10000); positive diagonal congruence gives symmetric nonnegative-row-sum diagonally dominant PSD matrix. Enumerate every local occupation, not a symmetry-projected physical subspace; reflection symmetries used only for data encoding. Floating iteration proposes weights, integer replay proves them.

For n at or above tailStart, the one-body hopping norm is bounded by 21/40 via positive comparison vector 8 at end sites and 13 in the middle. Potential minimum at fixed n is the sum of the n smallest onsite incremental costs 2d_i j, j≥0 with d_i∈{U/20,3U/40}. Since each sequence increases, a prefix tie-breaking selection is feasible. Subtract (21/40)n and μ(n−8). The tail bound at its starting n exceeds the certified local floor, and the next marginal cost exceeds 21/40+μ, hence the lower bound is nondecreasing for every later occupation. This covers the full unrestricted Hilbert space with no physical cutoff.

## Replay and results
`node regenerate_verify.js --witness` proposes and verifies exact weights. The frozen compressed weights in witness.json.gz are consumed by separate standard-library `python3 verify_frozen.py`, which checks all 943806 exact expanded rows, all five analytic tails, and exact finite operator coverage and metadata. bounds.json gives all exact site/total values and prior floors with source hashes. Original smaller witnesses preserved. The large-U perturbative leading local lowering coefficient changes from 13.55525/U for the six-site witness to 12.8/U, giving intuition for why bigger patches help but no claim of phase identification or finite-U accuracy.

