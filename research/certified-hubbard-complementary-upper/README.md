# Certified Enclosure for the $8\times 8$ Periodic Hubbard Model at $U/t = 8$, $N_\uparrow = N_\downarrow = 28$

## Problem Statement and Main Result

We consider the single-band repulsive Hubbard Hamiltonian on the periodic $8\times 8$ square torus ($M = 64$ sites, $128$ nearest-neighbour bonds, $t = 1$, $U = 8$):
$$H = -\sum_{\langle ij\rangle, \sigma\in\{\uparrow,\downarrow\}} \left(c^\dagger_{i\sigma} c_{j\sigma} + c^\dagger_{j\sigma} c_{i\sigma}\right) + 8 \sum_{i=1}^{64} n_{i\uparrow} n_{i\downarrow},$$
restricted to the fixed particle-number sector $N_\uparrow = N_\downarrow = 28$ ($1/8$ hole doping), with ground-state energy per site $\varepsilon_0 = E_0 / 64$.

Running `run.py` in the exact CI sandbox (`physics-sandbox-amd64`, single-threaded NumPy + Python stdlib, zero `scipy`, zero Monte Carlo, zero $S = 0$ assumption, and zero reliance on `eigvalsh`/`eigh` accuracy in certification) proves the exact rational enclosure:
$$-0.99586071 \le \varepsilon_0 \le -0.68782610,$$
which lies strictly inside our claimed interval:
$$\varepsilon_0 \in [-0.99587,\; -0.6873].$$

- **Certified upper bound (`-0.68782610`, claimed `-0.6873`):** improves upon the elementary free-electron bound (`-0.05085`), the uncertified UHF estimate (`~ -0.597`), and the best previously recorded certified upper bound (`-0.6806`) by more than $6.7\times 10^{-3}$ (exact run margin $7.2\times 10^{-3}$).
- **Certified lower bound (`-0.99586071`, claimed `-0.99587`):** strictly exceeds $-1.000$ and improves upon the elementary free-electron lower bound (`-1.58211`) by $+0.586$.

---

## 1. Rigorous Proof of the Lower Bound ($\varepsilon_0 \ge -0.99586071$)

### 1.1 Exact Symmetry Reduction Without Assuming $S = 0$

Let $|\Psi\rangle \in \mathcal{H}_{28,28}$ be any normalized ground state of $H$ in the sector $N_\uparrow = N_\downarrow = 28$. Let $G = \mathbb{Z}_8^2 \rtimes D_4$ ($|G| = 512$) be the space group of the periodic $8\times 8$ torus, and let $U_{\uparrow\leftrightarrow\downarrow}$ be the spin-flip unitary swapping $c_{i\uparrow} \leftrightarrow c_{i\downarrow}$. Because $H$ commutes with $G$ and $U_{\uparrow\leftrightarrow\downarrow}$, and $U_{\uparrow\leftrightarrow\downarrow}$ preserves the sector $N_\uparrow = N_\downarrow = 28$, the mixed density matrix
$$\rho = \frac{1}{2|G|} \sum_{g \in G} \left( U_g |\Psi\rangle\langle\Psi| U_g^\dagger + U_g U_{\uparrow\leftrightarrow\downarrow} |\Psi\rangle\langle\Psi| U_{\uparrow\leftrightarrow\downarrow}^\dagger U_g^\dagger \right)$$
satisfies $\rho \succeq 0$, $\mathrm{Tr}(\rho) = 1$, $\mathrm{Tr}(H\rho) = E_0$, and is **exact** translation-invariant, $D_4$-invariant, and spin-flip symmetric. Moreover, because $H$ is real symmetric in the position basis, we may choose $|\Psi\rangle$ real, which combined with spatial inversion $-I \in D_4$ ensures that its momentum-space 1-RDM and 2-RDM
$$n_k = \mathrm{Tr}(\rho\, c^\dagger_{k\uparrow} c_{k\uparrow}) = \mathrm{Tr}(\rho\, c^\dagger_{k\downarrow} c_{k\downarrow}),$$
$$D_{\uparrow\downarrow}(q; k, k') = \mathrm{Tr}(\rho\, c^\dagger_{k\uparrow} c^\dagger_{q-k,\downarrow} c_{q-k',\downarrow} c_{k'\uparrow}), \qquad D_{\uparrow\uparrow}(q; k, k') = \mathrm{Tr}(\rho\, c^\dagger_{k\uparrow} c^\dagger_{q-k,\uparrow} c_{q-k',\uparrow} c_{k'\uparrow})$$
are real, symmetric, $D_4$-invariant, and satisfy the exact linear particle-number contraction identities (with $N_e = 28$):
$$\sum_k n_k = N_e, \qquad \sum_q D_{\uparrow\downarrow}(q; k, k) = N_e n_k, \qquad \sum_{q \ne 2k} D_{\uparrow\uparrow}(q; k, k) = (N_e - 1) n_k.$$
No spin-singlet ($S = 0$) hypothesis is used anywhere; every Gram matrix below is positive semidefinite on every state in $\mathcal{H}_{28,28}$.

### 1.2 Operator Splitting: Exact $2\times 2$ Plaquette + 2-RDM DQG Dual

We split the Hamiltonian identically as
$$H = \bar{W}_C + (H - \bar{W}_C), \qquad \bar{W}_C = \frac{1}{8} \sum_{g \in D_4} \sum_{r \in \mathbb{Z}_8^2} U_{T_r g} W_C U_{T_r g}^\dagger,$$
where $W_C$ is an explicit Hermitian two-body operator supported on the $4$-site plaquette $C = \{(0,0), (1,0), (0,1), (1,1)\}$, parameterized by exact `float64` real symmetric tensors $(t_{ab}, V^{\uparrow\downarrow}_{ab,cd}, V^{\uparrow\uparrow}_{p_1,p_2})$.

1. **Exact $2\times 2$ Fock-space lower bound on $W_C$:** Because $W_C$ conserves $(n_\uparrow, n_\downarrow)$ on the $4$-site plaquette, $W_C$ block-diagonalizes into $25$ finite matrices $W_C^{(n_\uparrow, n_\downarrow)}$ of dimension $\binom{4}{n_\uparrow}\binom{4}{n_\downarrow} \le 36$ for $(n_\uparrow, n_\downarrow) \in \{0,\dots,4\}^2$. In each sector we certify $\lambda_{\min}(W_C^{(n_\uparrow, n_\downarrow)}) \ge \lambda_C^{\mathrm{cert}}$ via Cholesky factorization $W_C^{(n_\uparrow,n_\downarrow)} - \lambda I = L L^T + E$ with Higham GEMM Frobenius error bounds and Weyl's inequality. Thus $\frac{1}{64}\mathrm{Tr}(\rho \bar{W}_C) = \mathrm{Tr}(\rho W_C) \ge \lambda_C^{\mathrm{cert}}$.
2. **Exact Fourier mapping to momentum space:** Using the exact $8$-point lattice trig table $\{0, \pm 1, \pm\sqrt{1/2}\}$ (no `libm` trigonometric drift), $\mathrm{Tr}(\rho \bar{W}_C)$ is mapped identically to momentum-space coefficients $(dc_n, dc_{Dud}, dc_{Duu})$ with explicit Higham Frobenius error bounds.
3. **Factored PSD DQG dual certificate for $H_{\mathrm{eff}} = H - \bar{W}_C$:** Every translation-, $D_4$-, and spin-flip-symmetric 2-RDM satisfies the seven blockwise positive semidefiniteness conditions ($D_{\uparrow\downarrow}(q), D_{\uparrow\uparrow}(q), Q_{\uparrow\downarrow}(q), Q_{\uparrow\uparrow}(q), G_{\uparrow\downarrow}(p), G_+(p), G_-(p) \succeq 0$ for all $q, p \in \mathbb{Z}_8^2$, plus the $65\times 65$ augmented $G_{+,0} \succeq 0$ at $p=0$). We unpack embedded low-rank factors $Z_b^{(q)}$ and **define** the exact dual matrices as $Y_b^{(q)} = Z_b^{(q)}(Z_b^{(q)})^T$, which are **PSD by construction** without trusting any eigensolver.
4. **Cholesky-Weyl residual certification & exact `Fraction` assembly:** Computing the exact dual adjoint $\sum_{b,q} \langle Y_b^{(q)}, M_b^{(q)}(n, D_{\uparrow\downarrow}, D_{\uparrow\uparrow}) \rangle = \mathrm{const}_S + \langle g_n, n\rangle + \langle W_{ud}, D_{\uparrow\downarrow}\rangle + \langle W_{uu}, D_{\uparrow\uparrow}\rangle \ge 0$ with rigorous Higham Frobenius error propagation, folding exact gauge multipliers $(\alpha_k, \beta_k)$ into the residuals $(R_{ud}, R_{uu})$, and certifying $\lambda_{\min}(R_{ud}^{(q)}) \ge \lambda_{ud}^{\mathrm{cert}}$ and $\lambda_{\min}(R_{uu}^{(q)}) \ge \lambda_{uu}^{\mathrm{cert}}$ across all $64$ momenta $q \in \mathbb{Z}_8^2$ by Cholesky + Higham Weyl bounds yields, in exact `fractions.Fraction` arithmetic:
$$\varepsilon_0 \ge \lambda_C^{\mathrm{cert}} + \frac{-\mathrm{const}_S^{\mathrm{hi}} + N_e \mu_n^{\mathrm{lo}} + N_e^2 \min(0, \lambda_{ud}^{\mathrm{cert}}) + N_e(N_e-1)\min(0, \lambda_{uu}^{\mathrm{cert}})}{64} \ge -0.99586071.$$

---

## 2. Rigorous Proof of the Upper Bound ($\varepsilon_0 \le -0.68782610$)

### 2.1 Variational Trial State in $\mathcal{H}_{28,28}$

We map the $8\times 8$ lattice onto a 1D MPS ordering $(x, y)$ with $x = 0,\dots,7$ and folded $y$-ordering $[0, 7, 1, 6, 2, 5, 3, 4]$ (minimizing vertical bond range on the periodic cylinder) and encode the exact $128$-bond periodic torus Hamiltonian $H$ as a sparse Jordan-Wigner MPO with local basis $\{|0\rangle, |\uparrow\rangle, |\downarrow\rangle, |\uparrow\downarrow\rangle\}$ and exact $U(1)_\uparrow \times U(1)_\downarrow$ quantum-number conservation.

1. Starting from an anti-phase period-4 stripe product state in $(N_\uparrow=28, N_\downarrow=28)$, we construct a symmetry-preserving MPS $|\psi_0\rangle$ via fast `float32` two-site cylinder DMRG ($\chi = 96 \to 224 \to 416 \to 672 \to 1024$) followed by one 1-site polish sweep.
2. To capture correlations across the $8$ periodic $x$-wrap bonds ($x=7 \leftrightarrow x=0$) absent from the cylinder MPO, we variationally fit a second symmetry-preserving MPS $|\phi_{\mathrm{wrap}}\rangle \approx H_{\mathrm{wrap}} |\psi_0\rangle$ ($\chi = 448$).
3. Both $|\psi_0\rangle$ and $|\phi_{\mathrm{wrap}}\rangle$ are promoted to `float64` and right-canonicalized via exact QR sweeps, forming an explicit two-dimensional trial subspace $\mathrm{span}\{|\psi_0\rangle, |\phi_{\mathrm{wrap}}\rangle\} \subset \mathcal{H}_{28,28}$.

### 2.2 Implementation-Independent Higham Frobenius Certification

Because the variational principle holds for *any* nonzero vector $|\Psi\rangle = c_0|\psi_0\rangle + c_1|\phi_{\mathrm{wrap}}\rangle \in \mathcal{H}_{28,28}$, the DMRG/fitting stage is completely untrusted; rigor rests solely on certifying the $2\times 2$ overlap matrix $S_{ij} = \langle\psi_i|\psi_j\rangle$ and torus Hamiltonian matrix $H_{ij} = \langle\psi_i|H|\psi_j\rangle$:

- **Right-isometry norm certification (zero `eigvalsh` trust):** At each site $k$ and left quantum sector $q_L$, we form the matricized MPS block $M_{k,q_L}$ and rigorously upper-bound $\|M_{k,q_L}\|_2 \le \sqrt{1 + \|M_{k,q_L} M_{k,q_L}^T - I\|_F}$ using Higham's GEMM error bound $\gamma_{c+1}\|M\|_F^2$ and `frob_upper`.
- **Backward contraction error recurrence (spectral norm):** Contracting from site $k = 63$ down to $0$ against the exact $128$-bond torus MPO $H$, the backward error recurrence propagates the **spectral norm** $\|\tilde{E}_{k,w}\|_2$ via $\|\mathcal{A}_b (O \otimes \tilde{E}) \mathcal{A}_k^T\|_2 \le \|O\|_2\, n_{\mathrm{bra}}[k]\, n_{\mathrm{ket}}[k]\, \|\tilde{E}\|_2$ (avoiding the $\sqrt{4} = 2$ factor that the Frobenius norm would incur on $I_4 \otimes \tilde{E}$), using $\|O\|_2 = 1$ for every local fermionic operator in `OPS_SPARSE`. Every local GEMM and addition error block is bounded in Frobenius norm via Higham's bounds (`U_EPS = 2^{-53}`, `ETA_SUB = 2^{-1074}`), which bounds its spectral norm via $\|\Delta\|_2 \le \|\Delta\|_F$, and propagated and local error sums are accumulated separately with exact Higham summation denominators $(1 - \gamma_{N+4})^{-1}$. At the scalar root ($1\times 1$ matrix at $k = 0$), spectral norm equals absolute value.
- **Independent sector check:** `precompute_mps_cert_norms` verifies $U(1)_\uparrow \times U(1)_\downarrow$ quantum-number conservation $q_R = q_L + q(s)$ on every site tensor and boundary sectors $q_L=(0,0)$, $q_R=(28,28)$ directly on the `float64` basis tensors, so the certifier does not trust the DMRG or fitting code.
- **Exact rational Rayleigh quotient:** Choosing exact rational weights $(c_0, c_1) \in \mathbb{Q}^2$ (from an untrusted generalized eigensolve hint) and evaluating numerator upper bound $N_{\mathrm{hi}}$ and denominator bounds $0 < D_{\mathrm{lo}} \le D_{\mathrm{hi}}$ strictly in `fractions.Fraction`, we obtain the proved upper bound
$$\varepsilon_0 \le \frac{N_{\mathrm{hi}}}{64\, D_{\mathrm{hi}}} \le -0.68782610,$$
with certified contraction error radii $\max_{i,j} S_{r,ij} = 7.99\times 10^{-9}$ and $\max_{i,j} H_{r,ij} = 3.99\times 10^{-6}$.

---

## 3. Startup Self-Tests and Reproducibility

Before computing the $8\times 8$ enclosure, `run.py` runs three exact Fock-space self-tests (`0.17s` in CI Docker):
1. **MPO vs. exact Fock ED (`4`-site ring, $2+2$, $U=8$):** verifies both the Jordan-Wigner MPO construction and the Higham contraction certifier against exact Fock diagonalization, plus tests `certify_min_eig_cholesky`.
2. **$2\times 2$ cluster Fourier adjoint identity:** verifies exact duality between real-space cluster operators $(t, V^{\uparrow\downarrow}, V^{\uparrow\uparrow})$ and momentum-space coefficients $(dc_n, dc_{Dud}, dc_{Duu})$ to $< 10^{-12}$.
3. **Exact DQG positivity and dual adjoint on $2\times 2$ torus ($S=0$ and $S=1$):** verifies all seven DQG blocks ($D, Q, G$) and the dual adjoint identity directly on exact translation- and spin-flip-averaged Fock eigenstates spanning both spin-singlet ($S=0$) and spin-triplet ($S=1$) sectors to $< 10^{-11}$.

### Exact CI Sandbox Verification (`physics-sandbox-amd64`)

- **Command:** `docker run --platform linux/amd64 --network none --cpus 1 --memory 2g --memory-swap 2g --pids-limit 128 --read-only --tmpfs /tmp:size=256m --cap-drop ALL --security-opt no-new-privileges -v <dir>:/work:ro physics-sandbox-amd64 timeout 600 python -I /work/run.py`
- **Result:** `ExitCode=0`, `OOMKilled=false`, wall time **`434.15s`** (`self_tests=0.17s`, `lb_cert=0.43s`, `ub_cert=432.89s`), output `{"interval": ["-0.99586071", "-0.68782610"]}`.
- **Format & claim checks:** passes `tools/physics_evidence_check.py` and `tools/physics_claim.py` with exit code `0`.
