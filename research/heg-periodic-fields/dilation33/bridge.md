# Relax the parent at a fixed Hamiltonian

For each phase and twist use A = Selected at 32 with its scaled coordinates unchanged and B = Carry at 33. The independent paths from both distributions are essential when a Slater factor changes. Both local energies use the Hamiltonian at 33. In [dilate.py](dilate.py), a positive gain means B has lower energy.

## From sampled anchors to a common proposal

Let $x$ be the translation midpoint, $h$ the relative displacement in the common primitive cell and $\psi_{j,L/R}=\psi_j(x\mp h/2)$. Use the **signed** localized amplitude including both bounded angular layers. Trial $j$ samples one anchor with unnormalized density $\psi_j^2 F_j$, where $F=1+|\nabla\log|\psi_\mathrm{parent}||^2/(3N)$. Draw $h$ from a wrapped Gaussian with density $g_j$ relative to uniform measure if the sampled anchor is the midpoint and uniformly otherwise. Undo the sampled shift to get the midpoint for both trials. With $\lambda=.65$, summing out the anchor gives

$$
D_j=\lambda g_j(h)\psi_{j,M}^2 F_{j,M}
+\frac{1-\lambda}{2}\left(\psi_{j,L}^2F_{j,L}+\psi_{j,R}^2F_{j,R}\right).
$$

Use each trial's **own** Gaussian width and its bare gradients for all three $F$ terms, including on the other trial's sample. A common translation-invariant dressing factors out of this sum within a trial, but it remains in the relative density $D_B/D_A$. For the uniform fluid take $L=R=x$ and $D_j=\psi_j^2F_j$. All integrations have the same scaled domain. $Z_j=\int D_j$ is the positive sampling norm. It differs from the projected norm.

Solve the equal-source Bennett equation for $u=\log Z_B/Z_A$ with $p_B=\mathrm{logistic}(\log D_B-\log D_A-u)$, $\langle p_B\rangle_{\rm mix}=1/2$, $p_A=1-p_B$. Each source always has mass one half. Define $a_{j,s}=\psi_{j,s}/\sqrt{D_j}$ and $w_j=2p_j a_{j,L}a_{j,R}$. Then $d_j=\langle w_j\rangle_{\rm mix}$ is the projected norm divided by $Z_j$. Average the two endpoint kinetic energies and add the common potential using these signed weights. The inequality $|a_{j,s}|\le\sqrt{2/(1-\lambda)}$ controls the factors. It supplies no bound on the local energies. Evaluate the 32 donor kinetic and potential with prefactors $(32/33)^2$ and $32/33$ respectively. They have the same units as B, µHa per electron.

## A null test and a paired gain

For $f=a_{A,L}a_{B,R}$ and $g=a_{A,R}a_{B,L}$ the normalized overlap is $\langle\sqrt{p_Ap_B}(f+g)\rangle_{\rm mix}/\sqrt{d_Ad_B}$. Define

$$
C=\frac{\langle\sqrt{p_Ap_B}
[f(T_{A,L}-T_{B,R})+g(T_{A,R}-T_{B,L})]\rangle_{\rm mix}}{\sqrt{d_Ad_B}} .
$$

The two terms represent the off-diagonal difference between applying the kinetic operator to the two states in opposite orders. The periodic or antiperiodic boundary products match. Translation projection commutes with the Hamiltonian and the common potential cancels. Thus $C=0$ in expectation even for distinct nodes. Report the raw bridge gain, both independent direct estimates, $C$, and the diagnostic gain minus $C$ for the fixed common gauge. The role of this last subtraction is to cancel the first-order local derivative noise for nearby states. Reversing the relative wavefunction sign would also reverse the useful sign of the control. No adjustment for an observed gain is allowed.

Re-solve the root for every deleted chain, start and time split. For lag and block errors, under a perturbation of source mass the influence of the fitted root is $(p_B-1/2)/\langle p_Ap_B\rangle_{\rm mix}$ before source centering. The log derivatives of $p_A,p_B,\sqrt{p_Ap_B}$ with respect to the root are $p_B,-p_A,(p_B-p_A)/2$. Apply the product and ratio rules, then test against adding point mass at the first row of each source. Also test equal trials, exchange, log offsets of thousands, endpoint replay errors and both archived energy normalizations. The 32 starts are broad and narrow guarded starts. New 33 starts are uniform and ordered. Keep their definitions distinct. The 32 paths also generated the forecast, so this comparison is correlated with it.
