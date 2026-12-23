# O-30 endpoint-response field (Muse, 2026-12-23, research only)

Field (gaussian-density-field library page): g_i = -c sum_j exp(-a|d_ij|^2) d_ij,
d_ij = x_i-x_j (MIC), a=4 pi^2 b. Under a displacement pattern u,
delta g_i = sum_j K_ij (u_i-u_j), K_ij=-exp(-a|d|^2)(I-2a d d^T).
Explicit term (sources fixed): (sum_j K_ij) u_i. Endpoint term (sources move):
-sum_j K_ij u_j. Exact cases: N=2, u=g gives endpoint/explicit = +1;
uniform u gives -1 (translation invariance). No universal 0.5.

Synthetic test (endpoint.py, seed 20261223, u=g, aggregate over 500 configs):
norm ratio |endpoint|/|explicit| = 1.22-2.02 (N=26 uniform, b=0.5-4),
1.54-3.20 (N=74 uniform), up to 3.32 clustered. Projection ratio
<g.endpoint>/<g.explicit> is ill-conditioned (denominator near zero, K
indefinite): values from -213 to +33 across N/b/kind, sign flips.
Conclusion: a generic 0.5x endpoint term does not explain projected-score
time 28.37 vs amplitude 18.97 (ratio 1.495). The endpoint response is
typically larger than explicit in norm and mode-dependent; explaining the
1.5 needs the actual learned field on its own configurations, not a
kernel identity. Negative result preserved.
