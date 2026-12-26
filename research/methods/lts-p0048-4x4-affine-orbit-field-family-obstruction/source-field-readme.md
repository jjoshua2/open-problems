# Certified Upper Bound on the Staggered Magnetization of the 2D Spin-1/2 Square-Lattice Heisenberg Antiferromagnet

**Problem ID:** `certified-enclosure-of-the-staggered-magnetization-of-the-sp-p-0048`  
**Certified Enclosure:** `["0", "0.05972"]` (i.e., $0 \le \underline{\mu} \le \overline{\mu} \le 0.05972$, equivalently $m_s = \sqrt{3\mu} \le 0.423273$)  
**Improvement over Known Certified Upper Bound:** Reduces the known certified upper bound from the trivial $b = 1/12 = 0.083333\ldots$ by $0.023613\ldots$ ($28.3\%$ narrower).

---

## 1. Statement of the Result

For even $L \ge 4$, let $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$ with nearest-neighbor steps $e_1=(1,0)$, $e_2=(0,1)$, and let
$$H_L = \sum_{x \in \Lambda_L} \sum_{i=1}^{2} \mathbf{S}_x \cdot \mathbf{S}_{x+e_i}, \qquad \mathbf{S}_x = \tfrac{1}{2}\boldsymbol{\sigma}_x,$$
act on $(\mathbb{C}^2)^{\otimes \Lambda_L}$. By the Lieb–Mattis theorem, $H_L$ has a unique ground state $\Omega_L$ with energy $E_0(L) = L^2 e_0(L)$ and total spin $\mathbf{S}_{\mathrm{tot}}\Omega_L = 0$. Letting
$$M_L = \sum_{x \in \Lambda_L} (-1)^{x_1+x_2} S_x^1, \qquad \mu_L = \frac{\langle \Omega_L, M_L^2 \Omega_L \rangle}{L^4}, \qquad \underline{\mu} = \liminf_{\substack{L \to \infty \\ L\text{ even}}} \mu_L, \qquad \overline{\mu} = \limsup_{\substack{L \to \infty \\ L\text{ even}}} \mu_L,$$
the lower bound $0 \le \underline{\mu}$ is immediate since $M_L^2 \ge 0$. This submission proves rigorously, uniformly over all sufficiently large even $L$, that
$$\overline{\mu} \;\le\; \frac{5972}{100000} \;=\; 0.05972.$$

The proof has three self-contained stages, all verified by [`run.py`](./run.py) using exact rational (`fractions.Fraction`) arithmetic and outward-rounded IEEE-754 Higham/Weyl/Gershgorin error bounds:

1. **Theorem 1 (Staggered-Field Legendre Upper Bound, §2):** For any $h > 0$, if
   $$e_0^{\mathrm{UB}} \;\ge\; \limsup_{\substack{L \to \infty \\ L\text{ even}}} e_0(L) \qquad\text{and}\qquad e_{\mathrm{LB}}(h) \;\le\; \liminf_{\substack{L \to \infty \\ L\text{ even}}} \frac{1}{L^2}\,\lambda_{\min}(H_L - h M_L),$$
   with $e_0^{\mathrm{UB}} > e_{\mathrm{LB}}(h)$, then
   $$\overline{\mu} \;\le\; \frac{(m^*)^2}{3}, \qquad m^* := \frac{e_0^{\mathrm{UB}} - e_{\mathrm{LB}}(h)}{h}.$$
2. **Stage 1 (§3 — Certified Variational Energy Upper Bound):** Using a repeated-bulk real MPS on a width-$W=6$ strip ($\chi=64$) dressed by an exact rational Cayley $SO(4,\mathbb{Q})$ 2-qubit seam circuit and tiled over $L_x = 1500$ columns ($9000$ sites per periodic tile), `run.py` certifies
   $$\limsup_{\substack{L \to \infty \\ L\text{ even}}} e_0(L) \;\le\; e_0^{\mathrm{UB}} \;\le\; -0.6644671.$$
3. **Stage 2 (§4 — Certified Staggered-Field Lower Bound at $h = 9/20$):** Using a $4\times 4$ ($N=16$) $U(1)$ staggered-field zero-sum cluster decomposition of $H_L - h M_L$ at $h = 9/20$, exact `Fraction` $\mathbb{Z}^2 \rtimes D_4$ zero-sum and $D_4$-invariance audits, and a posteriori Cholesky residual Weyl bounds across all nine magnetization sectors $n_\uparrow \in \{0, 1, \dots, 8\}$ (covering all $2^{16} = 65{,}536$ states by exact unitary spin-flip equivalence), `run.py` certifies for every even $L \ge 8$:
   $$\frac{1}{L^2}\,\lambda_{\min}(H_L - \tfrac{9}{20} M_L) \;\ge\; e_{\mathrm{LB}}(\tfrac{9}{20}) \;\ge\; -0.8549251.$$
4. **Stage 3 (§5 — Exact Rational Combination):** Combining the exact `Fraction` values `e0_ub` and `e_h_lb` computed by `run.py` (with outward-rounded checks $m^* \le (-0.6644671 - (-0.8549251)) / (9/20) = 0.42324$ and $(m^*)^2 / 3 \le 0.0597107 < 0.05972$) yields
   $$\overline{\mu} \;\le\; 0.0597107 \;<\; 0.05972.$$

---

## 2. Proof of Theorem 1 (Staggered-Field Legendre Upper Bound)

**Theorem 1.** Let $h > 0$, and suppose $e_0^{\mathrm{UB}} \ge \limsup_{L\to\infty} e_0(L)$ and $e_{\mathrm{LB}}(h) \le \liminf_{L\to\infty} L^{-2}\lambda_{\min}(H_L - h M_L)$ (limits over even $L$), with $m^* := (e_0^{\mathrm{UB}} - e_{\mathrm{LB}}(h))/h > 0$. Then
$$\overline{\mu} \;\le\; \frac{(m^*)^2}{3}.$$

*Proof.* For even $L \ge 4$, partition $\Lambda_L = A \sqcup B$ into the two sublattices $A = \{x : x_1+x_2\text{ even}\}$ and $B = \{x : x_1+x_2\text{ odd}\}$, with $|A|=|B|=L^2/2$ (an even integer). Write $\mathbf{S}_A = \sum_{x \in A}\mathbf{S}_x$, $\mathbf{S}_B = \sum_{x \in B}\mathbf{S}_x$, $\mathbf{S}_{\mathrm{tot}} = \mathbf{S}_A + \mathbf{S}_B$, and $A_L := M_L / L^2 = (S_A^1 - S_B^1)/L^2$.

**Step 1 (Singlet decomposition and exact law of $A_L$).** Since $\mathbf{S}_{\mathrm{tot}}\Omega_L = 0$ and $\mathbf{S}_A^2, \mathbf{S}_B^2$ commute with $\mathbf{S}_{\mathrm{tot}}$, the Clebsch–Gordan selection rule $|S_A - S_B| \le S_{\mathrm{tot}} = 0$ forces $S_A = S_B$ on $\Omega_L$. Thus $\Omega_L$ decomposes orthogonally over integer sublattice spins $S \in \{0, 1, \dots, L^2/4\}$:
$$\Omega_L = \sum_{S=0}^{L^2/4} \alpha_S \psi_S, \qquad \sum_{S=0}^{L^2/4} |\alpha_S|^2 = 1,$$
where each unit vector $\psi_S$ satisfies $\mathbf{S}_{\mathrm{tot}}\psi_S = 0$ and $\mathbf{S}_A^2\psi_S = \mathbf{S}_B^2\psi_S = S(S+1)\psi_S$. Within each multiplicity copy of the $(S_A=S, S_B=S, S_{\mathrm{tot}}=0)$ sector, the unique spin singlet in the $S^1$-eigenbasis is
$$\frac{1}{\sqrt{2S+1}} \sum_{m=-S}^{S} (-1)^{S-m} |S, m\rangle_A \otimes |S, -m\rangle_B.$$
Since $M_L = S_A^1 - S_B^1$ has eigenvalue $2m$ on $|S, m\rangle_A \otimes |S, -m\rangle_B$, the spectral measure of $A_L = M_L/L^2$ in $\psi_S$ is the exact uniform distribution on $\{2m/L^2 : m = -S, -S+1, \dots, S\}$. Setting $r_S := 2\sqrt{S(S+1)}/L^2$ and $a_S := 2S/L^2$, we have
$$\langle \psi_S, A_L^2 \psi_S \rangle = \frac{1}{L^4(2S+1)}\sum_{m=-S}^{S} (2m)^2 = \frac{4S(S+1)}{3L^4} = \frac{r_S^2}{3}, \qquad \mu_L = \frac{1}{3}\sum_{S=0}^{L^2/4} |\alpha_S|^2 r_S^2.$$
Note that for all $S \in \{0, \dots, L^2/4\}$ and $L \ge 4$:
$$r_S^2 \le \frac{4(L^2/4)(L^2/4+1)}{L^4} = \frac{1}{4} + \frac{1}{L^2} \le \frac{5}{16} < 1,$$
and $0 \le r_S - a_S = \frac{2(\sqrt{S(S+1)} - S)}{L^2} < \frac{1}{L^2}$ (since $\sqrt{S(S+1)} < S + \tfrac{1}{2}$ for all $S \ge 0$).

**Step 2 (Uniform tail-weight lower bound).** Suppose for contradiction that $\overline{\mu} > (m^*)^2/3$. Choose $c > m^*$ and $\eta > 0$ such that $\overline{\mu} > c^2/3 + \eta$, and choose $\epsilon \in (0, \min((c-m^*)/2, c/2))$ so that $c - \epsilon > m^*$. Define the $1$-Lipschitz non-negative cutoff
$$f(a) := \max\!\big(0,\; a - (c - \epsilon)\big).$$
Let $(L_k)$ be an increasing sequence of even integers $L_k \ge \max(4, \sqrt{4/\epsilon})$ with $\mu_{L_k} \ge c^2/3 + \eta$. For any $L = L_k$, since $r_S^2 < 1$:
$$\frac{c^2}{3} + \eta \le \mu_L = \frac{1}{3}\sum_{r_S < c} |\alpha_S|^2 r_S^2 + \frac{1}{3}\sum_{r_S \ge c} |\alpha_S|^2 r_S^2 \le \frac{c^2}{3} + \frac{1}{3}\sum_{r_S \ge c} |\alpha_S|^2,$$
whence $\sum_{r_S \ge c} |\alpha_S|^2 \ge 3\eta$. For any $S$ with $r_S \ge c$, we have $a_S > r_S - 1/L^2 \ge c - \epsilon/4$ (using $L \ge \sqrt{4/\epsilon}$). Every integer $m \le S$ with $2m/L^2 \in [c - \epsilon/2,\, a_S]$ satisfies $f(2m/L^2) \ge \epsilon/2$. Because $a_S = 2S/L^2$ is itself a grid point of spacing $2/L^2$ and $a_S - (c - \epsilon/2) \ge \epsilon/4$, the number of such integers $m$ is
$$\left\lfloor \frac{a_S - (c - \epsilon/2)}{2/L^2} \right\rfloor + 1 \;\ge\; \frac{\epsilon/4}{2/L^2} \;=\; \frac{\epsilon L^2}{8}.$$
Since $2S + 1 \le L^2/2 + 1 \le L^2$, the exact uniform law on $\psi_S$ yields
$$\langle \psi_S, f(A_L)^2 \psi_S \rangle \;\ge\; \frac{\epsilon L^2 / 8}{2S+1} \cdot \left(\frac{\epsilon}{2}\right)^2 \;\ge\; \frac{\epsilon^3}{32}.$$
Summing over $S$ with $r_S \ge c$ gives the uniform lower bound
$$\|f(A_L)\Omega_L\|^2 \;=\; \sum_{S=0}^{L^2/4} |\alpha_S|^2 \langle \psi_S, f(A_L)^2 \psi_S \rangle \;\ge\; 3\eta \cdot \frac{\epsilon^3}{32} \;=\; \frac{3\eta\epsilon^3}{32} \;>\; 0.$$

**Step 3 (Exact double-commutator energy bound).** Define the unit trial vector $\phi_L := f(A_L)\Omega_L / \|f(A_L)\Omega_L\|$. Because $f$ vanishes on $(-\infty, c-\epsilon)$, $\phi_L$ lies in the spectral subspace $\{A_L \ge c-\epsilon\}$, so
$$\frac{1}{L^2}\langle \phi_L, M_L \phi_L \rangle = \langle \phi_L, A_L \phi_L \rangle \ge c - \epsilon.$$
For the energy of $\phi_L$, since $H_L \Omega_L = E_0(L)\Omega_L$ and $f(A_L)$ is self-adjoint, the identity $[f, [H_L, f]] = 2 f H_L f - f^2 H_L - H_L f^2$ gives
$$\langle f(A_L)\Omega_L,\; (H_L - E_0(L)) f(A_L)\Omega_L \rangle \;=\; \frac{1}{2}\langle \Omega_L,\; [f(A_L), [H_L, f(A_L)]]\,\Omega_L \rangle.$$
Write $H_L = \sum_{b \in E(\Lambda_L)} h_b$ over the $2L^2$ nearest-neighbor bonds $b = \{u, v\}$ with $u \in A$, $v \in B$, and split $h_b = S_u^1 S_v^1 + V_b^+ + V_b^-$, where
$$V_b^+ := \tfrac{1}{2} S_u^{(1,+)} S_v^{(1,-)}, \qquad V_b^- := (V_b^+)^\dagger = \tfrac{1}{2} S_u^{(1,-)} S_v^{(1,+)}, \qquad S_x^{(1,\pm)} := S_x^2 \pm i S_x^3.$$
Then $[S_u^1 S_v^1, f(A_L)] = 0$. Since $u \in A$ and $v \in B$, $M_L$ acts on $\{u, v\}$ as $+S_u^1 - S_v^1$, so $V_b^\pm$ shifts the eigenvalue of $A_L$ by exactly $\pm \delta$ where $\delta := 2/L^2$. Directly on any eigenstate $|a\rangle$ of $A_L$,
$$[f(A_L), [V_b^\pm, f(A_L)]]\,|a\rangle = -\big(f(a\pm\delta) - f(a)\big)^2 V_b^\pm |a\rangle,$$
giving the exact operator identity $[f(A_L), [V_b^\pm, f(A_L)]] = -\big(f(A_L) - f(A_L \mp \delta)\big)^2 V_b^\pm$. Because $f$ is $1$-Lipschitz, $\|(f(A_L) - f(A_L \mp \delta))^2\|_{\mathrm{op}} \le \delta^2$; because $\|S_x^{(1,\pm)}\|_{\mathrm{op}} = 1$, $\|V_b^\pm\|_{\mathrm{op}} = \frac{1}{2}$. Therefore
$$\big\|[f(A_L), [h_b, f(A_L)]]\big\|_{\mathrm{op}} \;\le\; \delta^2 \cdot \tfrac{1}{2} + \delta^2 \cdot \tfrac{1}{2} \;=\; \delta^2 \;=\; \frac{4}{L^4}.$$
Summing over all $2L^2$ bonds yields $\langle f(A_L)\Omega_L, (H_L - E_0(L))f(A_L)\Omega_L \rangle \le \frac{1}{2}(2L^2)\frac{4}{L^4} = \frac{4}{L^2}$. Dividing by $L^2 \|f(A_L)\Omega_L\|^2$ gives
$$\frac{1}{L^2}\langle \phi_L, H_L \phi_L \rangle \;\le\; e_0(L) + \frac{4}{L^4 \|f(A_L)\Omega_L\|^2} \;\le\; e_0(L) + \frac{128}{3\eta\epsilon^3 L^4}.$$

**Step 4 (Variational contradiction).** By the variational principle applied to $H_L - h M_L$ on $\phi_L$ along $L = L_k$,
$$\frac{1}{L_k^2}\,\lambda_{\min}(H_{L_k} - h M_{L_k}) \;\le\; \frac{1}{L_k^2}\langle \phi_{L_k}, (H_{L_k} - h M_{L_k})\phi_{L_k}\rangle \;\le\; e_0(L_k) + \frac{128}{3\eta\epsilon^3 L_k^4} - h(c - \epsilon).$$
Taking $\liminf_{k\to\infty}$ gives $e_{\mathrm{LB}}(h) \le e_0^{\mathrm{UB}} - h(c - \epsilon)$, hence $c - \epsilon \le (e_0^{\mathrm{UB}} - e_{\mathrm{LB}}(h))/h = m^*$, contradicting $c - \epsilon > m^*$. Thus $\overline{\mu} \le (m^*)^2/3$. $\square$

---

## 3. Stage 1: Certified Variational Upper Bound $e_0^{\mathrm{UB}} \le -0.6644671$

### 3.1 Periodic Tiling and Exact Torus Reduction

Fix tile height $W = 6$ and tile width $L_x = 2 N_{\mathrm{pairs}} = 1500$, giving $N_{\mathrm{sites}} = W L_x = 9000$ spins per rectangular tile $T = \{0,\dots,L_x-1\} \times \{0,\dots,W-1\}$. We construct an explicit normalized variational state $|\Psi_{\mathrm{tile}}\rangle$ on $T$ (as a real MPS dressed by a unitary seam circuit across the vertical wrap boundary $y = W-1 \leftrightarrow y = 0$).

For any even $L \ge 2 \max(L_x, W)$, write $L = q_x L_x + r_x = q_y W + r_y$ with $0 \le r_x < L_x$ and $0 \le r_y < W$. Tile the $q_x L_x \times q_y W$ sub-rectangle of $\Lambda_L$ with $q_x q_y$ disjoint copies of the $L_x \times W$ tile, and place arbitrary product spins (e.g., $|\uparrow\rangle$) on the remaining $L^2 - (q_x L_x)(q_y W) = O(L)$ boundary sites. Let $|\Phi_L\rangle$ be the tensor product of $|\Psi_{\mathrm{tile}}\rangle$ over the $q_x q_y$ tiles and $|\uparrow\rangle$ on the boundary sites.

In the energy $\langle \Phi_L, H_L \Phi_L \rangle$:
- **Within each tile $T$:** Every internal horizontal bond $(x,y)\text{--}(x+1,y)$ ($0 \le x \le L_x-2$, $0 \le y \le W-1$) and internal vertical bond $(x,y)\text{--}(x,y+1)$ ($0 \le x \le L_x-1$, $0 \le y \le W-2$) is evaluated directly on $|\Psi_{\mathrm{tile}}\rangle$.
- **Vertical inter-tile seams:** For each pair of vertically adjacent tiles $T_1, T_2$, the seam bond connects site $(x, W-1)$ of $T_1$ to site $(x, 0)$ of $T_2$. Starting from the bare product state $|\Psi_0\rangle^{\otimes q_x q_y}$ across the $q_x q_y$ tiles, we apply the disjoint unitary seam circuit $U_{\mathrm{inter}}$, defined as the product over all vertical inter-tile seams and all columns $x = 0,\dots,L_x-1$ of the two-qubit gate $U_{x \bmod 2}$ acting on the inter-tile pair $\{(x, W-1)_{T_1}, (x, 0)_{T_2}\}$. Because $|\Psi_0\rangle^{\otimes q_x q_y}$ is a product state across distinct tiles, sites in $T_1$ and $T_2$ are uncorrelated before $U_{\mathrm{inter}}$ ($\langle O_{T_1} \otimes O'_{T_2} \rangle = \langle O_{T_1}\rangle \langle O'_{T_2}\rangle$). Consequently, on the dressed multi-tile state $|\Phi_L\rangle = U_{\mathrm{inter}}|\Psi_0\rangle^{\otimes q_x q_y} \otimes |\uparrow\rangle^{\otimes \text{rem}}$, every bond touching an interior vertical seam evaluates identically in terms of the 1-site and 2-site expectations of the single-tile bare MPS $|\Psi_0\rangle$ (while the $O(L)$ boundary bonds of the incomplete wrap strip each satisfy $|\langle \mathbf{S}_u \cdot \mathbf{S}_v\rangle| \le 1/4$):
    1. **Vertical seam bond** at column $c$ into a bilinear form $v_1(c, W-1)^T Q_{\mathrm{vert}}[c \bmod 2]\, v_1(c, 0)$ in the 1-site expectation vectors $v_1(k) = (1, \langle S_k^x \rangle, \langle S_k^z \rangle)^T$ of $|\Psi_0\rangle$ (note $\langle S_k^y \rangle = 0$ identically because $|\Psi_0\rangle$ is real!).
    2. **Vertical interior bonds adjacent to the seam** ($r = 0$ and $r = W-2$ in column $c$) into bilinear forms $v_1^T Q_{\mathrm{1g}}\, v_2$ between the 1-site vector on the opposite tile and the 2-site real expectation vector $v_2(u, v) = (1, \langle S_u^x\rangle, \langle S_u^z\rangle, \langle S_v^x\rangle, \langle S_v^z\rangle, \langle S_u^x S_v^x\rangle, \langle S_u^x S_v^z\rangle, \langle S_u^z S_v^x\rangle, \langle S_u^z S_v^z\rangle, \langle S_u^y S_v^y\rangle)^T$ on $|\Psi_0\rangle$.
    3. **Horizontal seam-edge bonds** ($r = 0$ and $r = W-1$ between columns $c$ and $c+1$) into bilinear forms $v_2((c, W-1), (c+1, W-1))^T Q_{\mathrm{2g}}\, v_2((c, 0), (c+1, 0))$ coupling the 2-site vectors of the top edge of $T_1$ and the bottom edge of $T_2$.
    4. **All remaining interior bonds** ($1 \le r \le W-3$ vertical, $1 \le r \le W-2$ horizontal) are untouched by $U_{\mathrm{inter}}$ and equal $\langle \mathbf{S}_u \cdot \mathbf{S}_v \rangle$ on $|\Psi_0\rangle$.
- **Horizontal inter-tile cuts:** Between horizontally adjacent tiles (at $x = L_x - 1$ of one tile and $x = 0$ of the next), there are $W = 6$ uncut bonds per tile. Since the eigenvalues of $\mathbf{S}_u \cdot \mathbf{S}_v$ are $-\frac{3}{4}$ and $+\frac{1}{4}$ (so $\mathbf{S}_u \cdot \mathbf{S}_v \le \frac{1}{4} I$), each horizontal inter-tile cut bond contributes at most $+1/4$, adding at most $W/4 = 6/4 = 3/2$ per tile.

Hence, for every even $L \ge 2 L_x$, the per-tile energy upper bound $E_{\mathrm{tile}}^{\mathrm{hi}}$ satisfies
$$e_0(L) \;\le\; \frac{\langle \Phi_L, H_L \Phi_L \rangle}{L^2} \;\le\; \frac{q_x q_y E_{\mathrm{tile}}^{\mathrm{hi}} + O(L)}{L^2} \;\xrightarrow[L \to \infty]{}\; \frac{E_{\mathrm{tile}}^{\mathrm{hi}}}{W L_x},$$
so $\limsup_{L\to\infty} e_0(L) \le E_{\mathrm{tile}}^{\mathrm{hi}} / N_{\mathrm{sites}}$.

### 3.2 Exact Rational Cayley Seam Gates and Exact 8-Qubit Self-Test

The two-qubit seam gates $U_0 = U_{\mathrm{even}}$ and $U_1 = U_{\mathrm{odd}} = U_0^T$ are exact rational orthogonal matrices in $SO(4, \mathbb{Q})$ built from the Cayley transform of a Givens rotation in the $\{|\uparrow\downarrow\rangle, |\downarrow\uparrow\rangle\}$ subspace with rational parameter $t = 905/10000$:
$$c = \frac{1 - t^2}{1 + t^2}, \qquad s = \frac{2t}{1 + t^2}, \qquad U_0 = \begin{pmatrix} 1 & 0 & 0 & 0 \\ 0 & c & -s & 0 \\ 0 & s & c & 0 \\ 0 & 0 & 0 & 1 \end{pmatrix}, \qquad U_1 = U_0^T.$$
In `run.py`, `build_exact_givens_Us` verifies $U_0^T U_0 = I_4$ and $U_1^T U_1 = I_4$ in exact `Fraction` arithmetic. `build_exact_gate_tables` derives all dressed-bond bilinear coefficient matrices ($Q_{\mathrm{vert}}$, $Q_{\mathrm{1g}}$, $Q_{\mathrm{2g}}$) in exact `Fraction` arithmetic, and `run_exact_8q_self_test` independently verifies every single table entry to **exact `Fraction(0)` error** by computing $\langle \psi_A \otimes \psi_B | U^\dagger h_{\mathrm{bond}} U | \psi_A \otimes \psi_B \rangle$ directly on two explicit rational 4-qubit statevectors (an 8-qubit product state).

### 3.3 Real MPS Encoding and Rigorous Higham Error Propagation

The bare tile state $|\Psi_0\rangle$ is a 1-column spin-flip repeated-bulk real MPS of bond dimension $\chi = 64$:
- `MPS_BLOB` stores the 6 real $64\times 64$ site tensor pairs $(A_r^{(0)}, A_r^{(1)})$ ($r=0,\dots,5$) and right boundary vector $v_{\mathrm{cap}}$ quantized to `int16 * 2^{-11}` (`40,365` bytes LZMA+Base85).
- Upon decoding, `decode_and_reorthogonalize_mps_1col` performs a deterministic left-to-right reduced QR sweep with positive-diagonal sign fixing (`diag(R) > 0`), producing exact binary64 tensors $(M_r^{(0)}, M_r^{(1)})$ with $\|M_r^{(0)T} M_r^{(0)} + M_r^{(1)T} M_r^{(1)}\|_2 \le 1 + 10^{-13}$. Odd columns use the spin-flipped cell $(M_r^{(1)}, M_r^{(0)})$; boundary sites $k = 0$ and $k = N_{\mathrm{sites}}-1$ are capped by $v_{\mathrm{cap}}$.
- Every MPS contraction is treated as an exact mathematical definition of $|\Psi_0\rangle$ from the IEEE-754 binary64 arrays $(M_k^{(0)}, M_k^{(1)})$ (no approximation to an external DMRG state is assumed: any valid nonzero vector $|\Psi_0\rangle$ gives a rigorous variational upper bound!).
- `step_left_spec` and `step_right_trace` track rigorous spectral-norm and trace-norm enclosures of the left and right transfer environments using Higham's GEMM bound ($\|\widehat{AB} - AB\|_F \le \gamma_k \|A\|_F \|B\|_F + (k\sqrt{mn}+1)\eta_{\mathrm{sub}}$, with $u = 2^{-53}$, $\eta_{\mathrm{sub}} = 2^{-1074}$, $\gamma_k = ku/(1-ku)$) and the exact operator-norm transfer constant $c_k \ge \|M_k^{(0)T} M_k^{(0)} + M_k^{(1)T} M_k^{(1)}\|_2$ bounded via a Gershgorin/Frobenius audit.
- Norm enclosure $Z = \langle \Psi_0 | \Psi_0 \rangle \in [z_{\mathrm{lo}}, z_{\mathrm{hi}}]$ satisfies $z_{\mathrm{lo}} > 0$ and $z_{\mathrm{err}}/z_{\mathrm{lo}} < 10^{-6}$. All 1-site and 2-site expectations are enclosed via `scalar_ratio_bounds`, all dressed bond energies via `eval_bilin_bound` (accounting for the exact `Fraction`-to-`float64` quantization error $Q_{\mathrm{err}}$ of every gate table entry), and the total tile energy $E_{\mathrm{tile}}^{\mathrm{hi}}$ is accumulated in exact `Fraction` arithmetic.
- Result certified by `run.py`:
  $$e_0^{\mathrm{UB}} \;\le\; -0.6644671.$$

---

## 4. Stage 2: Certified Staggered-Field Lower Bound $e_{\mathrm{LB}}(9/20) \ge -0.8549251$

### 4.1 Infinite-Lattice $\mathbb{Z}^2 \rtimes D_4$ Staggered-Field Zero-Sum Decomposition

By global $SU(2)$ spin-rotation invariance of $H_L$, $H_L - h M_L^x$ is unitarily equivalent to
$$H_L^{(z)}(h) := H_L - h M_L^z = \sum_{x \in \Lambda_L}\sum_{i=1}^{2} \mathbf{S}_x \cdot \mathbf{S}_{x+e_i} - h \sum_{x \in \Lambda_L} (-1)^{x_1+x_2} S_x^z, \qquad h = \frac{9}{20}.$$
Let $C = \{0, 1, 2, 3\}^2$ be the $4\times 4$ cluster ($N = 16$ sites) with local sublattice sign $\epsilon_u = (-1)^{u_1+u_2}$ for $u = (u_1, u_2) \in C$. We construct a Hermitian operator $h_C$ on $(\mathbb{C}^2)^{\otimes C}$ as a rational linear combination (denominators $10^6 \cdot |O_j|$) of seven $U(1)$-conserving local motif types on $C$:

| Motif Tag | Local Operator $O_m$ on $C$ | Transformation under global spin flip $X = \prod \sigma_v^x$ |
| :--- | :--- | :--- |
| `F` | $-\epsilon_u S_u^z$ | flips sign ($-\epsilon_u S_u^z \mapsto +\epsilon_u S_u^z$) |
| `ZZ` | $S_u^z S_v^z$ | invariant |
| `XY` | $S_u^x S_v^x + S_u^y S_v^y$ | invariant |
| `3ZZ` | $(-\epsilon_w S_w^z)(S_u^z S_v^z)$ | flips sign |
| `3XY` | $(-\epsilon_w S_w^z)(S_u^x S_v^x + S_u^y S_v^y)$ | flips sign |
| `4SS` | $(\mathbf{S}_a \cdot \mathbf{S}_b)(\mathbf{S}_c \cdot \mathbf{S}_d)$ | invariant |
| `4ZZ` | $(S_a^z S_b^z)(S_c^z S_d^z)$ | invariant |

Let $G_L = \Lambda_L \rtimes D_4$ (order $8 L^2$) act spatially on $\Lambda_L$ via $T_{t, g}(x) = t + g(x) \pmod L$. Every $(t, g) \in G_L$ has a well-defined sublattice parity $\chi(t, g) \in \{+1, -1\}$ such that $(-1)^{(t+g(u))_1 + (t+g(u))_2} = \chi(t, g)\,\epsilon_u$ for all $u \in \Lambda_L$ (because every $g \in D_4$ preserves $u_1 + u_2 \bmod 2$ up to a constant shift). Define the unitary
$$U_{t, g} := \begin{cases} T_{t, g}, & \chi(t, g) = +1, \\ T_{t, g} \cdot X, & \chi(t, g) = -1. \end{cases}$$
Because $X$ negates every odd-spin motif (`F`, `3ZZ`, `3XY`) and leaves every even-spin motif (`ZZ`, `XY`, `4SS`, `4ZZ`) invariant, $U_{t, g} O_m U_{t, g}^\dagger = O_{T_{t, g}(m)}$ holds **covariantly** for every motif type above (with the global sublattice parity $(-1)^{x_1+x_2}$ at every site of $\Lambda_L$!).

For every even $L \ge 8$, the $4\times 4$ cluster has diameter $3 < L/2$, so $C$ embeds injectively into $\Lambda_L$ and every motif $m \subset C$ has the exact same stabilizer size in $G_L = \Lambda_L \rtimes D_4$ as in $\mathbb{Z}^2 \rtimes D_4$. By the orbit-stabilizer theorem, averaging over $G_L$ yields:
$$\frac{1}{8}\sum_{(t, g) \in G_L} U_{t, g} h_C U_{t, g}^\dagger \;=\; \sum_{\mathcal{O}} \left(\sum_{\substack{m \subset C \\ m \in \mathcal{O}}} c_m\right) \frac{L^2}{|\mathcal{O}(\Lambda_L)|} \sum_{M \in \mathcal{O}(\Lambda_L)} O_M,$$
where $\mathcal{O}$ ranges over $\mathbb{Z}^2 \rtimes D_4$ equivalence classes of motifs. In `run.py`, `build_4x4_motif_terms` verifies in **exact `Fraction` arithmetic** that:
1. $\sum_{m \in \mathcal{O}_{\text{NN ZZ}}} c_m = 2$, and $|\mathcal{O}_{\text{NN}}(\Lambda_L)| = 2L^2$, giving coefficient $2 \cdot \frac{L^2}{2L^2} = 1$ on every nearest-neighbor $S_x^z S_{x+e_i}^z$;
2. $\sum_{m \in \mathcal{O}_{\text{NN XY}}} c_m = 2$, giving coefficient $1$ on every nearest-neighbor $S_x^x S_{x+e_i}^x + S_x^y S_{x+e_i}^y$;
3. $\sum_{u \in C} c_u = h = 9/20$, and $|\mathcal{O}_F(\Lambda_L)| = L^2$, giving coefficient $h$ on every site's $-(-1)^{x_1+x_2} S_x^z$;
4. $\sum_{m \in \mathcal{O}} c_m = 0$ identically for **every other orbit** $\mathcal{O}$.

Therefore, for **every even $L \ge 8$**, we have the exact operator identity
$$H_L^{(z)}(\tfrac{9}{20}) \;=\; \frac{1}{8}\sum_{(t, g) \in G_L} U_{t, g} h_C U_{t, g}^\dagger.$$
Since each $U_{t, g}$ is unitary, Weyl's inequality immediately yields
$$\frac{1}{L^2}\,\lambda_{\min}(H_L - \tfrac{9}{20} M_L) \;=\; \frac{1}{L^2}\,\lambda_{\min}(H_L^{(z)}(\tfrac{9}{20})) \;\ge\; \frac{1}{8 L^2} \sum_{(t, g) \in G_L} \lambda_{\min}(h_C) \;=\; \lambda_{\min}(h_C).$$

### 4.2 Exact Symmetry Block-Diagonalization Across All $2^{16}$ States

`build_4x4_motif_terms` also verifies in **exact `Fraction` arithmetic** that the motif coefficients $c_m$ are strictly invariant under all 8 spatial symmetries of $D_4$ acting on the $4\times 4$ cluster $C$. Because every motif conserves total $S_C^z$, $h_C$ is block-diagonal across the 17 sectors $n_\uparrow \in \{0, 1, \dots, 16\}$ (number of $|\uparrow\rangle$ spins in $C$).

- **Exact particle-hole / spin-flip equivalence ($n_\uparrow \leftrightarrow 16 - n_\uparrow$):** The reflection $r_x(x, y) = (3 - x, y)$ reverses sublattice parity $\epsilon_{r_x(u)} = -\epsilon_u$. Thus the unitary involution $W := T_{r_x} \cdot \prod_{u \in C} \sigma_u^x$ commutes exactly with $h_C$ ($W h_C W^\dagger = h_C$) and maps the $n_\uparrow$ sector isomorphically onto the $(16 - n_\uparrow)$ sector. Hence
  $$\lambda_{\min}(h_C) \;=\; \min_{0 \le n_\uparrow \le 8} \lambda_{\min}\!\big(h_C\big|_{n_\uparrow}\big).$$
- **Sector $n_\uparrow = 8$ ($\dim = 12{,}870$):** The staggered dihedral group $D_{4,\mathrm{stag}}$ of order 8 (generated by $r_{90}\cdot X$ and $r_x \cdot X$, where every sublattice-reversing element of $D_4$ is paired with global spin flip $X$) preserves $n_\uparrow = 8$ and commutes exactly with $h_C$. Its real irreducible representations decompose the sector into four 1D irreps ($A_1, A_2, B_1, B_2$ of dimensions $1723, 1520, 1640, 1587$) and one 2D irrep $E = E_+ \oplus E_-$ of dimension $2 \times 3200 = 6400$. The two partners $E_+, E_-$ are exact eigenspaces of $r_x \cdot X$ (which preserves $E$) with eigenvalues $+1$ and $-1$, intertwined unitarily by $r_{90} \cdot X$ (since $(r_{90}X)(r_x X) = -(r_x X)(r_{90}X)$ on $E$); because $r_{90} X$ commutes with $h_C$, $h_C|_{E_-}$ is unitarily equivalent to $h_C|_{E_+}$. `run.py` explicitly verifies the exact dimension sum $1723 + 1520 + 1640 + 1587 + 2 \cdot 3200 = 12{,}870$.
- **Sectors $n_\uparrow \in \{4, 5, 6, 7\}$:** The sublattice-preserving subgroup $D_2 = \{e, r_{180}, \text{swap}, r_{180}\circ\text{swap}\}$ of order 4 preserves every $n_\uparrow$ sector and commutes with $h_C$, splitting each sector into 4 exact 1D irreps (max block dimension $2930$). `run.py` explicitly verifies the dimension sum equals $\binom{16}{n_\uparrow}$ for every $n_\uparrow$.
- **Sectors $n_\uparrow \in \{0, 1, 2, 3\}$ ($\dim \le 560$):** Certified directly on the full sector (identity basis).

### 4.3 Rigorous A Posteriori Cholesky Residual Weyl Certification

For every sector $n_\uparrow \in \{0,\dots,8\}$ and every symmetry block $P_b \in \mathbb{R}^{\dim \times d}$:
1. **Basis orthonormality bound (`e_orth`):** Because $P_b$ is built orbit-by-orbit with at most 2 vectors per orbit (each supported on $\le 8$ computational basis states), $P_b^T P_b - I_d$ is block-diagonal with blocks of size $1\times 1$ or $2\times 2$. `build_symmetry_blocks_sparse` bounds $\|P_b^T P_b - I_d\|_2 \le e_{\mathrm{orth}} < 10^{-11}$ by exact Gershgorin row sums plus dot-product rounding.
2. **Hamiltonian assembly error (`asm_err`):** `build_4x4_sector_matrix_and_err` bounds $\|H_{\mathrm{exact}} - \widehat{H}\|_2 \le \mathrm{asm\_err}$ by summing the exact `Fraction`-to-`float64` coefficient rounding errors (weighted by each motif's exact operator norm) plus Higham accumulation bounds on the diagonal and off-diagonal 1-flip/2-flip sparse terms.
3. **Projection error (`e_proj`):** `project_block_dense_and_err` forms $\widehat{M} \approx P_b^T \widehat{H} P_b$, symmetrizes $M_{\mathrm{sym}} = \frac{1}{2}(\widehat{M} + \widehat{M}^T)$, and tracks the entrywise absolute sum $M_{\mathrm{abs}}$ directly to obtain an exact Higham Frobenius bound $\|M_{\mathrm{sym}} - P_b^T \widehat{H} P_b\|_F \le e_{\mathrm{proj}}$.
4. **A posteriori Cholesky Weyl bound (`certify_block_min_eig_cholesky`):** For target shift $\tau = -0.854925$, we form $A = M_{\mathrm{sym}} - \tau I_d$ and compute an approximate Cholesky factor $L = \mathrm{cholesky}(A)$. **No accuracy of `np.linalg.cholesky` is assumed:** for *any* real matrix $L$, $L L^T \succeq 0$ mathematically! Computing $\widehat{L L^T}$ with Higham Frobenius error $e_{LL^T}$ via `matmul_with_frob_err(L, L.T)` yields
   $$e_{\mathrm{res}} \;\ge\; \|(M_{\mathrm{sym}} - \tau I_d) - L L^T\|_F \implies M_{\mathrm{sym}} \;\succeq\; (\tau - e_{\mathrm{res}}) I_d.$$
   Combining with $e_{\mathrm{proj}}$, $\mathrm{asm\_err}$, and $\|P_b\|_2^2 \le 1 + e_{\mathrm{orth}}$ gives
   $$P_b^T H_{\mathrm{exact}} P_b \;\succeq\; \mathrm{raw\_lb} \cdot I_d, \qquad \mathrm{raw\_lb} := \tau - (1+10^{-9})\big(e_{\mathrm{res}} + e_{\mathrm{proj}} + \mathrm{asm\_err}(1+e_{\mathrm{orth}})\big) - 2\eta_{\mathrm{sub}}.$$
   Since every nonzero $y = P_b x \in \mathrm{col}(P_b)$ satisfies $(1 - e_{\mathrm{orth}})\|x\|^2 \le \|y\|^2 \le (1 + e_{\mathrm{orth}})\|x\|^2$, dividing $\mathrm{raw\_lb}$ by $(1 - e_{\mathrm{orth}})$ when $\mathrm{raw\_lb} < 0$ (or by $(1 + e_{\mathrm{orth}})$ when $\mathrm{raw\_lb} \ge 0$), with outward $8u|\mathrm{raw\_lb}|$ rounding, certifies $\lambda_{\min}(H_{\mathrm{exact}}|_{\mathrm{col}(P_b)}) \ge \mathrm{cert\_lb}$.

Taking the minimum over all blocks across $n_\uparrow \in \{0,\dots,8\}$ certifies
$$\lambda_{\min}(h_C) \;\ge\; e_{\mathrm{LB}}(\tfrac{9}{20}) \;\ge\; -0.8549251.$$

---

## 5. Stage 3: Final Combination and Reproducibility

In `run.py`, `main()` converts both certified bounds to exact `Fraction` values, computes
$$m^* = \frac{e_0^{\mathrm{UB}} - e_{\mathrm{LB}}(9/20)}{9/20} \;\le\; 0.42324, \qquad \overline{\mu} \;\le\; \frac{(m^*)^2}{3} \;\le\; 0.0597107 \;<\; 0.05972,$$
asserts the exact rational inequality `mu_ub_exact <= Fraction("0.05972")`, and prints the certified interval JSON:

```json
{"interval": ["0", "0.05972"]}
```

### Verification Summary

- **Dependencies:** Python 3.12 standard library (`os`, `base64`, `gc`, `json`, `lzma`, `math`, `fractions`, `itertools`) + core `numpy` only; single-threaded (`OPENBLAS_NUM_THREADS=1`, etc. set before `import numpy`).
- **Determinism & Sandbox:** Deterministic execution under `python -I run.py` with `--network=none --cpus 1 --memory 2g --memory-swap 2g`.
- **Self-tests run on every execution:** Exact `Fraction` $SO(4,\mathbb{Q})$ orthogonality check, exact 8-qubit `Fraction` gate-table statevector audit (`0` error), exact `Fraction` $\mathbb{Z}^2 \rtimes D_4$ zero-sum orbit audit, exact `Fraction` $D_4$ motif invariance audit, and exact sector dimension-sum checks for all $n_\uparrow \in \{0,\dots,8\}$.
