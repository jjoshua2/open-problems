# Audit and reduce three disjoint fluid comparisons

[tail_summary.py](tail_summary.py) reads only the three [tailpair](tailpair.md) reports for Refit 64, Refit 128 and Flex 128 at $r_s=31$. No sampler, project imports, native code or raw position banks are needed. Use Python 3.10 or later with assertions enabled. From the HEG research root run

~~~bash
nice -n 19 python3 motion/tail_summary.py --smoke
nice -n 19 python3 motion/tail_summary.py
~~~

The first command checks the three `tailpair_*_smoke.json` files. It reports validation status only and writes nothing. The second requires all three full files and creates `motion/data/tail_summary.json` and `motion/data/tail_summary.md`. Use `--data DIR` for another input directory and `--out /tmp/tail-repeat` for a fresh output prefix. The default prefix is `tail_summary` under the input directory. Existing outputs are protected. Allow a few seconds on one CPU.

## Primary comparison

Write $q=|\nabla_X\log|\psi||^2$ in scaled coordinates, $c=3N$ and $I=1[q>10c]$. Each job estimates physical tail mass as $p=\sum wI/\sum w$. Mobile (D) samples the direct law with unit weights. The guide (G) samples a density proportional to $\psi^2(1+q/c)$, with $w=(1+q/c)^{-1}$. The primary contrast is $p_D-p_G$. A positive sign means more estimated physical tail mass under Mobile. Raw guide visits describe its tilted law.

Within a job the reported errors use delete-chain ratios. Pool jobs equally within each twist and then give the twists equal weight. For independent estimates $x_j$ and coefficients $a_j$, use $\sum_j a_j x_j$ with error $\sqrt{\sum_j a_j^2\sigma_j^2}$. Apply this separately to each common block length before taking the maximum, and also to lag and split errors. Start means even minus odd chains, broad minus narrow. Time means early minus late halves on the same paths. Preserve the paired time errors. Warnings include absolute tail-mass differences or split contrasts above two chain errors. These are correlated diagnostics. A job with no visits contributes a numerical zero empirical error to the saved pooling and receives a warning. This is unreliable precision even for a bounded observable.

## Other readouts

Each model has `all`, `10` and `11`. JSON quantities are [estimate, chain SE, maximum block SE, lag SE]. The `splits` fields for probability, energy and balance contain start and time pairs [difference, chain SE]. Energies are µHa/e. Probabilities in JSON are fractions. Markdown scales them by $10^4$. Under `counts`, entry rates use transitions from a saved low to a saved high divided by job seconds. Proposal entries include intermediate visits and the transition into the first saved state. A long residence can inflate visits without more entries. Neither count gives independent draws. ESS based on weights omits autocorrelation.

Let $K=10^6/(2Nr_s^2)$, $B=T-Kq$, $h=q/(10c+q)$ and $E_*=-30960$ µHa/e. The [partition](refitguide.md) uses
$$
E_P=E_*+D[(1-h)(E-E_*)]+G[h(E-E_*)],\qquad
B_P=D[(1-h)B]+G[hB].
$$
Here both means target the same physical law. The variance of $P-G$ equals the variance of the direct minus guided **core** contrast. For $D-P$ use the **tail** contrast. The reader checks both against the joint covariance. The hard contribution `hardB` averages $IB$ over the entire population. The smooth `tailB` averages $hB$. The normalization ratio satisfies $Z=1+(T-B)/(Kc)$ for the estimated means, and for a guide job also $Z=1/\bar w$. Near simple nodes the raw direct estimates of B, both B tails and Z can have divergent variance. Their reported errors are descriptive.

## Scope of verification

The reader checks model identifiers and pinned digests, common source manifests, exact configuration and seed schedule, unique whole-chain digests, reported reversal, motion and replay errors. It rebuilds the direct mass, chain SE and broad-minus-narrow contrast from counts, and checks run lengths and transition accounting. With $H$ hits and $M=\max(q/c)$, guided mass satisfies $H/(1+M)\le p\sum w\le H/11$. The JSON lacks per-hit weights and visit times. The reader checks this bound and recomputes pooling from the saved estimates. It checks split and block aggregation from jobs for E, B and tail mass, and from twists for all fields. It cannot reconstruct every within-job ratio, certify equilibrated paths or independently evaluate the Hamiltonian. The regular and smoke streams are separate.
