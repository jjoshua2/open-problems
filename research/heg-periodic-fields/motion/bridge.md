# Two independent banks for a nodal change

Research only. Compare two **frozen** polarized fluid trials, or two polarized crystal trials, at the same size, density, final twist and primitive translation cell. The sign convention is \(E_A-E_B\), positive when B is lower. Both banks must be direct HMC samples of their own pinned squared state. Keep training and selection banks separate from the two used to confirm a change. The program does not know how the parameters were selected.

## Reproduction

From research/heg-periodic-fields after building the day evaluators, run the finite-space controls. The next two commands check that identical models in separate HMC banks give zero paired gain. They require the X0 and X1 jobs at 128/31, final twist 10.

~~~bash
source motion/env.sh
research_cpu motion/bridge.py --test
research_cpu motion/bridge.py mxG128r31X010 mxG128r31X110 8419000 --per 32 --out bridgeSameG
research_cpu motion/bridge.py mxC128r31X010 mxC128r31X110 8419010 --per 32 --out bridgeSameC
~~~

For a change, pass the baseline and candidate **bank keys**, a fresh seed and a distinct output label. For example, in a shell with those variables defined,

~~~bash
research_cpu motion/bridge.py "$BASE_BANK" "$NEW_BANK" "$SEED" --per 512 --out "$LABEL"
~~~

Reserve six consecutive analysis seeds per call. Offsets 0 and 1 drive shifts, 2 and 3 drive subsampling, and 4 and 5 drive comparisons with [the bounded estimator](../grid/bounded.py). For each chain select evenly spaced rows with an independent random offset. Omitting --per takes the shorter bank length from both, so equal-length banks use every row. Specify an even length of at least 16. Each source needs an even chain count of at least six. For the final calculation, take enough draws for the long block checks. Use --chunk to adjust evaluation memory. The default of 128 keeps endpoint evaluations in small batches.

The default model factory is joint2:trial. A replacement named by --factory module:function must accept the metadata dictionary and fit name, and provide the same scaled day API and the same parameter and sector conventions. Custom evaluators need their own independent shift check. Only the standard fitted crystals receive a numerical replay of grid/bounded.integrate on the pinned audit rows. The motion path precedes release on PYTHONPATH. To rerun the older [day comparison](../day/compare2.py) with its [original estimator](../release/bridge.py), source day/env.sh in a separate shell.

## Joint proposal and signs

Write \(Q_i\) for the unnormalized sampling density for model \(i=A,B\), \(Z_i\) for its integral, and \(w_i\) for the signed projection weight conditional on a record. For a fluid take \(Q_i=\psi_i^2,\ w_i=1\) and evaluate the local energy on the sampled coordinates.

For a crystal use a joint record of the center coordinates \(Y\) and shift \(h\), measured relative to uniform shift measure in the common cell. For a draw from bank \(i\), choose anchor \(a=0,-1,+1\) with probabilities \(.65,.175,.175\). The midpoint anchor uses a wrapped Gaussian \(g_i(h)\) of width \(\sqrt{2/(N p_{0,i})}\) for orbital precision \(p_{0,i}\). The other two anchors use uniform shifts. If the pinned coordinates are \(X\), set \(Y=X-a h/2\) with the same vector added to each electron. Sum over the anchor choice. For each trial on that **same** record define \(M=\psi_i(Y)\), \(L=\psi_i(Y-h/2)\) and \(R=\psi_i(Y+h/2)\). Then

\[
 Q_i=.65g_i(h) M^2+.175(L^2+R^2),\qquad
 w_i=\frac{LR}{Q_i},\qquad |w_i|\le 1/.35 .
\]

Each trial uses its own Gaussian density even on the other trial's records. The image sum matches grid/bounded.py, with a guard requiring the closest omitted image to be over ten widths away. Integrating \(Q_i\) gives the pinned norm because common translations preserve volume. The signed numerator integrates a translation projector. Evaluate the mean endpoint local kinetic energy \(T_i\) and add the common Ewald potential \(V\) for \(E_i\). For the kinetic check use \(T_i-K\nabla\log|L|\cdot\nabla\log|R|\), with \(K=10^6/(2Nr_s^2)\) in µHa/e and coordinates in units of \(r_s\) bohr. For the fluid the two endpoints coincide. The code refuses exact zero endpoints because the correct product with the local energy can require unnormalized derivatives.

## Normalization and uncertainty

Average with fixed half mass on each independent source, denoted by brackets. Set \(\ell=\log Q_B-\log Q_A\). For \(\theta=\log(Z_B/Z_A)\), \(p=\operatorname{expit}(\ell-\theta)\) is the B posterior in the equal mixture. Solve the Bennett acceptance ratio equation \(\langle p\rangle=1/2\) by equating the forward posterior mean on A with the reverse mean on B. Evaluate both logistic tails directly. For any observable \(Y_i\) use

\[
 W_A=2(1-p)w_A,\quad W_B=2p w_B,\qquad
 R_i=\frac{\langle W_iY_i\rangle}{\langle W_i\rangle}.
\]

Multiplying the mixture by \(W_i\) gives \(Q_iw_i/Z_i\), which proves the ratio identity at the population normalization. This uses both nodal supports. The finite-sample normalization and energy ratios can have bias.

Delete each entire chain from one source at a time. Keep both source masses fixed, re-solve the normalization and recompute all ratios and their difference. For source \(j\) with \(m_j\) chains add \((m_j-1)\) times the population covariance of its deletion replicates. The time split uses paired deletions across halves. The even and odd start groups are disjoint.

For lag and block checks, the influence of \(\theta\) is \(D=(p-1/2)/\langle p(1-p)\rangle\). Put \(H_i=W_i(Y_i-R_i)/\langle W_i\rangle\) and \(s_A=p,\ s_B=-(1-p)\). The observable influence is

\[
 I_i=H_i+\langle H_i s_i\rangle D.
\]

This follows by differentiating the normalized weights at fixed configurations. Use \(I_A-I_B\) for the paired gain. Center within each source, apply [the lag and block estimators](../grid/uncertainty.py), and combine source variances with coefficients \(1/4\).

## Interpretation and controls

The JSON in motion/data contains **stats.gain.value** as the estimate and chain SE in µHa/e, plus start and time splits, lag SE and block errors. **energyA** and **energyB** have their own uncertainties. **ownGain** uses only each model's records with the new shifts. **pairedMinusOwn** is the correlated consistency check. The original full-bank energies are saved separately. The covariance array is ordered A, B, A minus B. The source endpoint sign counts depend on the orbital sign convention. A global sign change alone cannot establish node movement.

The overlap statistic \(4\langle p(1-p)\rangle\) ranges from zero for separated proposals to one for identical proposals. The signed weight fraction \(\langle W\rangle^2/\langle W^2\rangle\) excludes time correlation. Inspect signed cancellation, maximum relative weights, deletion stability, source shares, and motion. Small overlap or signed fraction below .1, mean sign below .2, maximum relative weight above 100, exhausted gain lag window and large split or balance residuals are screening warnings. A failed normalization, singular endpoint, nonpositive deletion norm or insufficient motion stops the comparison and writes a failure record. No amount of observed overlap rules out a pocket missed by both chains.

The --test mode enumerates a three-site translation group with two relative configurations, two signed amplitudes and different shift laws. Integer replication integrates both rational proposals exactly. The test compares with explicit projection and checks the failure of dropping signs. It also shifts one log density by 750, checks the equal-trial chain SE for unequal chain counts, and requires rejection of an unstable deletion and disjoint support. These tests are independent of the HEG native evaluator. They do not establish equilibration.

With \(m_A,m_B\) chains and \(t\) retained rows per chain the main pass uses \(2t(m_A+m_B)\) full trial evaluations in the fluid. The crystal uses twice that many endpoint evaluations and \(2t(m_A+m_B)\) additional midpoint scores. The 32-row control gives a local timing estimate including fixed input and audit costs. Record actual seconds and peak KiB for the full job. Report twists separately and only combine independent jobs with their prespecified weights.

