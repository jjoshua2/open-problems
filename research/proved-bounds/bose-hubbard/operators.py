"""Operator sets for the relaxation: which products of site operators enter each Gram block."""
from relax import STEPS, Block, Letters, Tables

O = (0, 0)
DIAGONAL = [(1, 1), (1, -1), (-1, 1), (-1, -1)]
SECOND = [(2, 0), (0, 2), (-2, 0), (0, -2)]
NEAR = {0: [], 1: STEPS, 2: STEPS + DIAGONAL, 3: STEPS + DIAGONAL + SECOND}


def build(L, M=3, reach=None, dressed=1, top=3, flags=2, two=0, three=0, pairs=1, hop=2, density=1, double=0, ground=0, greach=1, still=1, wrap=False, log=print):
    """Neighbour ranges: 0 none, 1 nearest, 2 also diagonal, 3 also straight distance 2.

    dressed: lowering operators next to a projector (levels up to `top`, `flags` projectors); two: lowering by two
    next to a raising operator; three: two lowering operators and a raising one on a path; pairs: raising and
    lowering operators (levels up to `hop`) and, if density is set, two projectors; double: two lowering
    operators; ground: pairs in the condition <O' [H, O]> >= 0; still: pairs in <[H, X]> = 0."""
    A = Letters(M, L if wrap else None)
    E = A.E
    adj = lambda ops: [tuple((p, A.adjoint[l]) for p, l in o) for o in ops]
    low = [E(m - 1, m) for m in range(1, M + 1)]
    flag = [E(m, m) for m in (0, 2, 3, 4, 5) if m <= M]
    lower = [((O, l),) for l in low]
    lower += [((O, l), (d, p)) for l in low[:top] for d in NEAR[dressed] for p in flag[:flags]]
    lower += [((O, E(m - 2, m)), (d, A.adjoint[l])) for m in (2, 3) for l in low[:2] for d in NEAR[two]]
    ends = [(d, e) for d in STEPS for e in STEPS if d < e]
    down = [(d, e) for d, e in ends] if three else []
    lower3 = [((d, low[0]), (e, low[0]), (O, A.adjoint[low[1]])) for d, e in down]         # two holes around a doublon
    raise3 = [((d, A.adjoint[low[1]]), (e, A.adjoint[low[1]]), (O, low[0])) for d, e in down]     # two doublons around a hole
    neutral = [((O, p),) for p in flag + [A.Q]]
    neutral += [((O, A.adjoint[k]), (d, l)) for d in NEAR[pairs] for k in low[:hop] for l in low[:hop]]
    neutral += [((O, p), (d, q)) for d in NEAR[density] for p in flag[:2] for q in flag[:2]]
    tail = [((O, A.B),)]
    blocks = [Block(A, lower + lower3 + tail, L, reach), Block(A, adj(lower + tail) + raise3, L, reach), Block(A, neutral, L, reach, one=True)]
    if double:
        both = [((O, E(m - 2, m)),) for m in range(2, M + 1)] + [((O, k), (d, l)) for d in NEAR[double] for k in low[:hop] for l in low[:hop]]
        blocks += [Block(A, both, L, reach), Block(A, adj(both), L, reach)]
    change = lambda r: [((O, A.adjoint[k]), (d, l)) for d in NEAR[r] for k in low[:M - 1] for l in low[:M - 1]]
    if ground:
        blocks.append(Block(A, [((O, p),) for p in flag if p != E(M, M)] + change(ground), L, greach, kind=1))
    return Tables(A, blocks, change(still), log)


def guess(A, U):
    """Rough scale of each operator, to balance the blocks: from the share of the levels it needs."""
    few = min(0.25, (4 / U)**2)
    share = {0: few, 1: 1.0, 2: few, 3: few**2 / 5, 4: few**3 / 50, 5: few**4 / 1000, 6: few**5 / 5e4}

    def size(kind, op):
        w = 1.0
        for _, l in op:
            if 1 <= l <= A.d**2:
                w *= share[(l - 1) % A.d]
            elif l in (A.Q, A.B, A.R):
                w *= share[A.d]
            elif l == A.Bd:
                w *= share[A.M]
        return max(w, 5e-4)**(-.32 if len(op) == 1 else -.25) * (0.3 if kind else 1)
    return size
