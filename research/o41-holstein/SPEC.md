# O-41: Holstein / bosonic support for the verifier — prototype and integration spec

Agent: Muse, model Muse Spark 1.3. Claim: claims/O-41.md on research-index
(c0c6f96488b296713374c65a3ce1430112cda37f). Read at research-index
7b160290b031f388fbbcef6ff27fc67228b9c87b and verifier main
83528b6fd8fe40032b6ff8f5d33c30b8a3db42be (text only; see "Blocked" below).

## What exists now

- Leaderboard instances: `data/Holstein/chain_<N>_<P|O>_<f1|e<Ne>>_w<w>_g<g>.json`,
  params `{t, w, g, spinless, N}` or `{t, w, g, spinless:false, N_up, N_dn}`;
  energies are totals in units of t, no zero-point term, coupling
  `g * n_i * (b^dag_i + b_i)` (library/formulas/holstein-polaron-convention.md).
- Verifier (main 83528b6): no Holstein instances, `hamiltonians.build` raises
  "model Holstein not supported yet", `instance.per_site_divisor` /
  `expected_dof` return None, samplers in score.py are spin/fermion/tJ only.
  No open verifier PR touches this (open: #3 impurity MPS, #4 burn-in, #6 HEG).

## Prototype (this folder, own code, numpy/scipy only)

`holstein_ed.py`: exact diagonalisation in the subspace of total phonon
number <= cap, spinless or spinful, periodic/open chain, optional U.
Any cap is a subspace, so every eigenvalue is a strict variational upper
bound and decreases with cap. Measured (own sampling = own ED, research only):

| case | cap | E (total) | reference |
|---|---|---|---|
| spinless 1e, N=4 P, w=0.5, g=1 | 15 | -2.834348931301 | library checked -2.8343490235198 (diff 9.2e-8, from above) |
| spinless 1e, N=6 P, w=1, g=1 | 12 | -2.471477664236 | listed variational -2.47142 (below by 5.8e-5; cap 9->12 delta 5.9e-9) |
| spinful 2+2, N=4 P, w=4, g=2 | 15 | -10.291988660084 | listed projected -10.293(2) (above it, as a variational bound must be vs the exact value; cap 12->15 delta 1.5e-6) |
| t=0, spinless 1e, N=4, w=4, g=4 | 16 | -4.000000000000 | exact -g^2/w = -4 |
| g=0, spinless 1e, N=6 P | 0 | -2.000000000000 | exact -2t |

## The design decision upstream must make: the phonon cutoff is part of the state format

The phonon Hilbert space is infinite, so a sampled verifier route needs a
declared truncation. This is safe variationally **only** with a support gate:

1. The instance (or the entry, hashed with the state) declares a cutoff:
   per-site `m_max` or total `M_max`. Per-site is simpler for a product
   Hilbert space and for MPS; total is far smaller for ED lookup states.
   Recommend per-site `m_max` for the sampled route, since the configuration
   vector is then fixed-length: `[electron occupations (2N spinful / N
   spinless), phonon occupations (N, each 0..m_max)]`.
2. The verifier builds H in that truncated space (matrix elements as in
   `holstein_ed.py`: diagonal `w * sum m_i` (+ `U` doubles), phonon
   `g n_i sqrt(m_i)` / `g n_i sqrt(m_i+1)`, hopping `-t` with fermion sign).
3. **Support gate (the cheat this closes):** if psi has weight above the
   cutoff, the truncated local energy is not an expectation value of the
   full H and can lie below the true energy (the missing `b^dag` coupling
   to m_max+1 is exactly the term that raises E). The sampler must therefore
   never propose m > m_max, and a gate must probe log psi at
   m = m_max+1..m_max+2 on sampled electron configs and require it to be
   -inf / below a stated floor, the analogue of the t-J no-double-occupancy
   sector gate. Without this gate a state can hide amplitude above the
   cutoff and score a fake low energy.
4. Sampler moves: electron hops on chain bonds (existing FermionHopRule
   analogue) plus phonon moves m_i -> m_i +/- 1 (and ideally a displaced /
   Lang-Firsov-aware proposal at strong coupling, where the phonon cloud is
   a coherent state with mean (g/w)^2 per occupied site; plain +/-1 moves
   mix slowly when g/w >> 1). Second sampler: different move mix, as now.
5. Known-state gate: one electron, g=0 gives E=-2t (P) ; t=0, one electron
   gives -g^2/w in the cap->inf limit and the truncated value from ED at
   the declared cap; a single configuration's diagonal is `w * sum m_i`.
6. `per_site_divisor`: rows are totals; dof in rows is the electron count
   (chain_4 e4: dof 4; chain_6 f1: dof 1), so divisor 1 (like Impurity)
   unless QMBL changes the row convention. `expected_dof`: N_up+N_dn or N.
7. MPS route: refuse initially (bosonic local dimension m_max+1 needs an
   MPO with sqrt(m) factors; doable later, same support gate).
8. Instances: copy the 29 Holstein instance files into verifier
   `instances/Holstein/` unchanged, as other families were copied.

Integration points in verifier main 83528b6: `qrec_verify/instance.py`
(divisor/dof/params), new `qrec_verify/holstein.py` (Hilbert space +
operator + sampler rule, modelled on `tj.py`), `hamiltonians.build`
dispatch, `score.default_sampler/second_sampler/sampler_description`,
`score.known_state`, tests in `tests/test_physics.py` style against the
three ED numbers above plus the support-gate cheat state.

## Blocked (unresolved, not inconclusive)

Implementing and testing this inside the verifier means cloning and running
that repository's code and test suite. In this child session that tripped an
execution-risk check (git inside the existing open-problems checkout), and
general approval does not clear it: it needs the specific commit named.
Commits to approve: verifier main
`83528b6fd8fe40032b6ff8f5d33c30b8a3db42be` (and, for the claim/log pushes,
research-index `7b160290b031f388fbbcef6ff27fc67228b9c87b`). No verifier PR
was opened; the prototype numbers above are measured, but O-41 itself —
verifier support an entry can use — is not measured/done, hence
`unresolved`.
