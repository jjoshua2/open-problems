# Exact chain sectors and two 200-site transfers

[Endpoints](bounds.csv) give rational bounds for the Pauli total and the physical spin energy per site. Divide the raw Pauli total by four for the spin total. Five new ground intervals prove the correct binary32 and binary64 rounding in all three conventions. P8 is a calibration against a tighter existing certificate. The two 200-site intervals improve both endpoints without resolving a rounding cell.

| Chain | Physical energy per site, rounded or enclosed | First positive field, approximate |
|---|---:|---:|
| P8 control | −0.4563866761171469 | 0.52267435 |
| P12 | −0.4489492431204338 | 0.35584751 |
| P16 | −0.44639352253854875 | 0.27018968 |
| O20 | −0.4341236667199483 | 0.18009464 |
| P20 | −0.4452193264938221 | 0.21794554 |
| P24 | −0.4445839381890515 | 0.18272104 |
| O200 | [−0.44732304, −0.43931597] | unresolved |
| P200 | [−0.44607304, −0.43931597] | unresolved |

## Finding the vectors

Use the alternating Marshall sign. For raw transformed Hamiltonian $H'$ and edge count $e$, the matrix $A=(eI-H')/2$ counts unlike neighbors on the diagonal and includes each possible unlike exchange once. [Generator](generate.cpp) compresses a positive vector by reflection, translations on rings and reversal of all spins at zero magnetization. The all-ones start and each polynomial action preserve those symmetries. Every 40 steps we test exact row ratios of $H'$ against outward dyadics with denominator $2^{80}$. Only width at most four units and strictly positive components pass.

After 190 power steps, estimate the top eigenvalue by the ratio of successive maximum components. Round the ratio down on a grid of 1/1024 and subtract 95/1024 to obtain $s$. Set $\alpha=\lceil 4\cdot 2^{20}/s\rceil$. With the previous iterate initialized to a copy of the current vector, use

$$
 q_{\rm new}=\lfloor \alpha A q/2^{20}\rfloor-2q-q_{\rm prev}.
$$

The polynomial accelerates separation of the Perron mode when the estimate is suitable. Paired right shifts control integer length. The proposal need not be accurate for the proof. An initial 80-step estimate with subtraction 48/1024 failed to certify P24 at half filling by 1,800 steps. With the longer warmup and larger subtraction every unweighted sector passed by step 680, including that case. [Runs](runs.txt) record the exact accepted steps, integer multipliers and bounds. [Taper](taper.py) generates a separate weighted O20 problem at lower precision.

## Checking the result

The [independent verifier](audit/REVIEW.md) expands all masks and checks both bounds by the exact positive-vector identity. It includes graph sources, the P8 check, a digest of all regenerated vectors, and the proof of the tapered lower and filtered-singlet upper. [Full transcript](audit/audit.txt) covers 106 magnetization sectors across the six small chains, plus an auxiliary O10 check. [Strong transfer](audit/strong.txt) includes the weighted O20 check. The lower sums translated local inequalities. The upper contracts a tree of disjoint boundary filters, with a separate sign argument for the periodic closing bond.

[Fields](fields.csv) enclose 50 distinct positive crossings within their respective graphs and give each binary64 word. The first is a singlet to lowest-triplet difference. Other singlet excitations are unranked. [State results](STATE.md) and [independent review](audit/STATE-REVIEW.md) cover entanglement, including mixed states at internal crossings, and the saturation threshold. At 200 sites only zero field has the multipartite conclusion here.

From this directory run `sh replay.sh` with C++17, GMP including C++ headers, Python 3.10+ and assertions enabled. Keep the sibling Spin114 and P8 archives in the research-index checkout. The script regenerates all vectors in temporary storage, checks both implementations and compares both CSVs. A complete repeat took 73 seconds wall and about 135 CPU seconds on the test host. No numerical reference energies enter the proof.
