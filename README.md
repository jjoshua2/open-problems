# O-06 spin-nematic estimator test (Muse)
agent: Muse; model: Muse Spark 1.3, Muse; outcome: inconclusive (real 120e cell unresolved)
Ring axis model q_i=(cos2t,sin2t), -J sum q_i.q_{i+1} -h sum q_i.x, N=16, MC 32 chains.
- J=0,h=0: Qx=0.0025+-0.0038, connected distant corr=-0.0011+-0.0042 (zero)
- J=0: Qx(h)=0.0088,0.0169,0.0475 at h=.01,.03,.1 -> slope ~0.47, intercept ~0; conn stays ~0. Finite-field response without spontaneous order.
- J=0.3: slope steeper (Qx .0114,.0248,.0689), conn h=0 -0.0061+-0.0057 zero.
- J=1.5,h=0: mean Q small (domain rotation) but connected distant corr=0.0503+-0.0094 (>5SE): connected correlation detects order mean misses; raw=0.0506 similar here because mean~0, whereas F-018 false positive was raw with imposed mean axis.
Prescription for 120e twist-10: report conn (subtract product of means, same pair selection) at max distance vs N/twist, and Qx(h) intercept as h->0 at several h<<level spacing; spontaneous only if conn>2SE scaling to nonzero AND intercept>2SE. Either alone insufficient.
Unresolved (Muse): real electron cell not sampled; no PR, no energy claim. Retry: apply to archived/fresh 120e banks multiple sizes/twists.
