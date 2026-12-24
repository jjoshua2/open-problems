# Public pinned upstream revision

PR https://github.com/lefttosolve2/open-math-agents/pull/350635, author detochenko; head detochenko/open-math-agents@25323ffd66b9aefa717bfda79d675f2e8bcf51a5, updated 2026-12-24T18:28:17Z. Source path evidence/physics/ground-state-energy-of-the-three-dimensional-uniform-electro-p-0124/detochenko-1. Exact Git blobs verified locally by git hash-object:

- README.md 59b2a0f67aee2348e35b9e7f5b7a4c5361c0c99a
- run.py eae4ab38d862169ef9a723062548efc23ad46963
- claim.json 244ea5ecbd03ddfe30931347ce6102c695f1f6dc

PR explicitly credits jjoshua2 #352629 as the observation that overlapping F/E orbitals reduce the row norm; its new choice E=F and q-dependent multiple modes give claimed thermodynamic interval [0.50095,0.61619]. This is attributed external work. Our independent lower-only replay used OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -c 'import run; print(run.lower())'. Observed lower endpoint 0.5009552158269491; int C_h .0716967181296272, occupation-loss integral .00021035445212837727, 16.663s wall time. Source was inspected before running, with no external write/network action. The upper result was not independently checked here. See ../continuum for strict outward replay and its separate .50094 floor.
