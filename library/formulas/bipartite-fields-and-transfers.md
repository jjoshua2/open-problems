---
title: Extremal magnetization, periodic length transfer and signed block trials
origin: ours
source:
models: Heisenberg, TFIsing
status: checked
checked_how: Separate proof reviews, integer spin exchanges, two graph sources and direct rational contraction on 2027-01-01
code: exact-spin-and-phonon-checks
experiments:
carries_to: J1J2, spin ladders
carry_tried: partly
added: 2027-01-01, Codex
---

For $H=\sum_{ij} J_{ij} S_i\cdot S_j-h\sum_i S_i^z$ on a finite connected bipartite graph with positive exchange and spin half, all ground density matrices are genuinely multipartite entangled for $|h|<\lambda_{\max}(\mathcal L_J)/2$. Choose the least occupied down count $k$. The full-support sector vector forces a triangular minor of size $1+\min(k,N-k,a,N-a)$ across a cut of size $a$. [Proof, postselection and limitations](../../research/bipartite-cuts/RESULT.md).

For Heisenberg tori with identical time-reversal invariant columns and positive facing couplings, the finite-temperature partition function in an even periodic direction is a limit of traces of powers of $KK^\dagger$. Free energy and ground energy per column are nondecreasing with even length. A smaller certified periodic square supplies a lower density for larger even rectangles. Twirling two copies handles an open end. [Exact hypotheses, counterchecks and tilted alternative](../../research/bipartite-cuts/ENERGY.md). Diagonal frustrated interactions need a fresh factorization.

[Marshall generator](../../research/spin-phonon/chains/README.md) uses a power warmup, polynomial filter and strict positive-vector ratio test. For an upper try integer blocks of fixed magnetization, evaluating internal edges by swap and external edges by single-site Z moments. [Ising circuits](../../research/ising-rotations/RESULT.md) use a separate two-layer controlled rotation with exact rational local contraction. The Heisenberg field theorem does not apply to a transverse field.
