# AP16 fixed seven-window weighted lower preflight — capacity NONWIN
Prospective claim claims/X-Holstein-AP16-weighted-seven-window-lower.md at actual eb5d801b551db2d33c3a65fa727b427c45816221, actual fresh audit cb0632ba24632996953bad4013fdb9afe171bfa3991d70b8ded34c8327159acb. Actual AP16 spinless fixed8 t=w=1,g=3/2, source54f057a69cddb4f83335aaa892a93ed674f05012. Prior independently verified six-window L−23.456 and U−22.541861316752t; no new lower.

Sole fixed m7 convolution of archived six-window K operators: W=(12,29,38,42,38,29,12)/200, T=(10,33,57,57,33,10)/200 each sum1; target local λ−.334 (would yield AP16 −23.344 if all sectors and transfer passed). Inherited K7=(K6_left+K6_right)/2 guarantees old λ without any new solve, not the prospective target. No weight/λ/threshold/cutoff scan. Fixed c=g=3/2, R70, θ=.3 sectors1/2 and 0 sector3. Frozen source method archived original six-window proof (commit f71bd5437600f4d5942645ef0f7fafd6b96d960e, SHA25642486f2825cae1a38f1984d2d12b2e7eb9705b6851b45c3f35458a8feb2a3d0e) adapted only as specified. One small symmetric electron hopping eigensolve for each local charge, positive φ=round(abs(ground eigenvector)*1e10), exact coefficients and all local tau row ratios retained in preflight.json. Numerical electron weights only a positive proposal, not energy proof.

## Exact preflight
Exact rational sqrt upper using isqrt at 10^10, per-mode score f_i as archived. For every one of all n=1,2,3 electron configurations and mode, analytic r>70 tail lower and threshold exclusion checked exactly (49,147,245 guards). For each electron mask, exact integer membership budget with denominator LCM of all finite per-mode score fractions; sorted per-mode relative costs; memoized DP counts all combinations satisfying remaining exact budget. Recurrence saturates only above remaining global cap (cap+1), which proves excess without continuing full census. No approximate float state count.

Results:
- n1 P=41,944 exact
- n2 P=1,331,013 exact
- n3 P≥1,500,001 proved by saturated exact recurrence; full count not measured
n3 exceeds fixed P≤1,500,000. Thus stopped as required before Q enumeration, sparse matrix, Schur correction, CG, positive full witness or λ PSD evaluation. No target candidate evaluated and no lower/phase inference. Capacity NONWIN, not proof that target λ is false; no retuning. Q cap was never reached/tested. Original wall .402397s, peak29,232KiB CPU0/1.

## Reproduce
Python3+NumPy (small electron eigensolves only). Run python launch-preflight.py. Complete fixed θ/weights, φ/tau exact receipts, per-electron counts and saturation status in preflight.json. All source and resource logs frozen; no public edit or external submission. No independent proof requested because author preflight blocked, but exact count lower bound independently checkable.
