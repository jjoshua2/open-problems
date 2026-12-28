# A small linear combination that is positive everywhere

Exploratory follow-up designed after the first 64/32 direct energies. Earlier F-138 reports small losses from applying a linearized Ritz step through a nonlinear gate. Here the **same linear combination** goes into the eigensystem and the evaluator. The trial uses only amplitudes with common nodes. There is no mixing of spin sectors or boundary conditions.

Use the four second factors $f_i=e^{V_i}$ from the matched test. Seek $R=1+\sum_i c_i(f_i-1)$ with a guaranteed floor of 1/4. For $|V_i|\le a=.45$, impose

$$
(1-e^{-a})\sum_{c_i>0}c_i + (e^a-1)\sum_{c_i<0}|c_i|\le 3/4 .
$$

This implies $1/4\le R\le 1+(3/4)e^a$ for **all configurations**. It allows signed coefficients, including extrapolation. At fixed pattern of signs the feasible set is a simplex with the origin and one signed extreme point per coordinate. Each extreme coordinate is $3/[4(1-e^{-a})]$ or $-3/[4(e^a-1)]$. Search the interior by solving the unconstrained symmetric generalized eigenproblem, and all boundary support/sign combinations by solving in their vertex bases. Normalize each eigenvector by its intercept. Keep all feasible stationary points including all vertices. This finite search contains a global optimum when the empirical overlap is positive definite. If a minimum has degenerate eigenvectors it can be moved within the eigenspace to a lower face. Directly check the bound before accepting a solution.

In basis $b=(1,f_i-1)$ and on Wide, take the signed averages $S=\langle b b^T\rangle$, $H=\langle(E_W-E_*)bb^T + D\rangle$. The first row and column of D vanish. Otherwise $D_{ij}=K f_i f_j \nabla V_i\cdot\nabla V_j$. Equivalently the gradient cost for R divided by its squared norm uses $\nabla\log R=\sum_i c_i f_i\nabla V_i/R$. These formulas follow by integrating by parts once with the common signed translation projection. Check all four diagonal trial energies independently.

Use panels 3–5 at 128/31 for this additional solve. Center the Hamiltonian separately at each job's measured Wide energy, normalize S and H by that job's signed mass and then combine with equal weights. This minimizes a ratio of mean matrices for training only. Trials can have slightly different norms in the two twists. Score the equal mean of the separate ratios throughout, preserving their covariance on common paths. As a control optimize just the Mixed coefficient.

The fresh rs32 panels are excluded from the solve. Keep both repetitions separate, use exactly the same c at 64 and 128 and keep the same phase-specific coefficients at both twists. Report even small losses relative to the best individual components. These are paired tests, with the same diagnostic requirements as in the [plan](plan.md). The training sample overlaps the **held-out** 31 panel of the original direction test, so a lower Ritz energy there cannot confirm transfer.
