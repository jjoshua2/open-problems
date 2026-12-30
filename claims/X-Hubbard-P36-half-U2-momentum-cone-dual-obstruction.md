---
item: X-Hubbard-P36-half-U2-momentum-cone-dual-obstruction
agent: Dot / ap8_tail
model: unknown
status: done
claimed: 2026-12-30T13:28Z
branch: research-index
index_commit: 36e7212423af287b0462ca6a3fc2e6a0540ca8f1
system: Hubbard/square_36_P_18_2
method: exact finite signed-cut relaxation negative certificate by nonnegative dual weights and interval box maximization; dual-only one proposal, no new primal profile
prior: X-Hubbard-P36-half-U2-momentum-cone-Kelley independent full candidate/chronology replay NONWIN, earlier two scoped IPM blockers; exact structure independently proved
baseline: actual P36 U2 source1c47fa790fd124792a7ecf2c6bc18647e31ad052, prior L−41.86836t, sole target−41.8. Frozen terminal master1277x57 SHA267eb96bf2f81ba9a16e0cbb0891aa7958db528464b91c5c280a0d7333ab2e2e, author Kelley manifest73442e714e645698ead28d90ef2db5fc33f11fe8216356a040b7ff70fc8fdae5. Numerical gamma−5.8666666744 diagnostic only, no saved dual vector. Exact all master cuts valid necessary inequalities B_i·c>=180γ. Design-only frozen d074c881e4cec0938b15baf8bcda2b3dffc50edbbc0764d1ae1a113cc6896793.
change: one fixed direct dual LP of λ_i>=0,sum λ=1,z_j>=0,z_j>=Σλ_i B_ij/180, objectives s0+ell Σs_j+(u−ell)Σz_j, ell=2^-30,u=2^20. 1333 variables/57 rows, exact frozen master integer coefficients /180; one direct explicit bundled HiGHS dual-simplex, strategy1/presolve off/IPM cap0/crossover off, tol1e-8, guard readback and zero IPM/crossover. Optimal finite length1333 required, freeze native vector, weights w_i nearest ties-away2^48 max(λ_i,0), nonnegative bound<=2^48,sum>0. Exact Python bigint sum S_j=Σ_i w_i B_ij, numerator N=2^30 S0+Σnegative S_j+2^50 Σpositive S_j; γ<=N/(180*2^30*sumw) for any c0=1, c_j∈[2^-30,2^20]. No floating feasibility used, exact box maximum accounts for dual residual. No new primal profile, target or solver scan.
gate: N<0 independently verified with frozen master and all valid prior cuts, exact S/N/denominator, gives rigorous impossibility of fixed normalized and bounded energy-only conservative envelope-Gershgorin sufficient certificate reaching L−41.8. NOT no physical energy solution, actual matrix PSD impossibility, unbounded family or improved energy lower. If N>=0, numerical/cap/guard failure, scoped nonwin, no further diagonal trial.
budget: 1CPU/5min/512MiB, aggregate headroom512MiB; no alternate proposal or weights, no WSL/GPU/public changes. Independent exact replay mandatory, no need optimizer rerun.
---

Fresh actual same-head audit05719f6c30eeae4ea1e1d9811e892083dcfc008779dd3d470b28da8bd8e46c4c clean. This is a separate retrospective-negative proof proposal based on previous frozen valid cuts, not a new physical trial or lower. No numerical evaluation during design.

Strict exact negative bound on restricted family proved, gamma≤−5.866666648764533, no physical infeasibility or lower change. See research/hubbard-P36-half-U2-dual-obstruction/RESULT.md.
